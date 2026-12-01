#!/usr/bin/env python3
"""Exact certificate for 21 relation pencils and minimal pd-2 auxiliaries.

All ranks are over Q. This certifies the open conditions in the manuscript
on finite purity and twenty-one exceptional modules, not all-power purity.
Run: python verify_minimal_auxiliaries_346.py --output result.json
Without --output, the complete JSON is written to stdout; no file is changed.
"""
import argparse
import json
from pathlib import Path
import sympy as s
from flint import fmpq_mat


RELATION_COLUMNS = [
    [1,0,0,0,0,0], [0,0,0,1,-1,2], [0,0,1,0,0,0],
    [0,0,0,1,0,0], [0,1,0,0,0,0], [1,0,1,-2,1,-2],
    [0,0,0,0,1,0], [0,0,0,0,0,1], [0,0,2,0,-1,1],
    [0,1,2,-2,-1,-1], [0,0,0,-1,-2,0], [0,0,-1,1,2,1],
]


def rank(m):
    if not m.rows or not m.cols:
        return 0
    a = fmpq_mat([[str(m[i,j]) for j in range(m.cols)] for i in range(m.rows)])
    return int(a.rank())


def encoded(m):
    # Exact rational strings, never truncation of rational coefficients.
    return [[str(m[i,j]) for j in range(m.cols)] for i in range(m.rows)]


def quotient_columns(m):
    basis = m.T.nullspace()
    q = s.Matrix.vstack(*[v.T for v in basis]) if basis else s.zeros(0,m.rows)
    assert q*m == s.zeros(q.rows,m.cols)
    assert rank(q) == q.rows == m.rows-rank(m)
    return q


def right_inverse(q):
    pivots = q.rref()[1]
    answer = s.zeros(q.cols,q.rows)
    block = q[:,list(pivots)].inv()
    for i,p in enumerate(pivots):
        answer[p,:] = block[i,:]
    assert q*answer == s.eye(q.rows)
    return answer


def validate_module(u,rel):
    d=u['d']
    assert len(u['x']) == 3 and len(u['y']) == 4
    assert all(a.shape == (d[1],d[0]) for a in u['x'])
    assert all(a.shape == (d[2],d[1]) for a in u['y'])
    for j in range(6):
        total = sum((rel[4*x+y,j]*u['y'][y]*u['x'][x]
                     for x in range(3) for y in range(4)),s.zeros(d[2],d[0]))
        assert total == s.zeros(d[2],d[0])


def module_json(u):
    return {'dimension':u['d'],'x_actions':[encoded(a) for a in u['x']],
            'y_actions':[encoded(a) for a in u['y']]}


def cochain(source,target,rel):
    """Standard length-two bound-quiver projective resolution, then Hom."""
    ud,nd=source['d'],target['d']
    c0=sum(ud[i]*nd[i] for i in range(3))
    c1=3*ud[0]*nd[1]+4*ud[1]*nd[2]
    c2=6*ud[0]*nd[2]
    d0=s.zeros(c1,c0)
    column=0
    for vertex in range(3):
        for row in range(nd[vertex]):
            for col in range(ud[vertex]):
                f=[s.zeros(nd[i],ud[i]) for i in range(3)]
                f[vertex][row,col]=1
                image=[]
                for x in range(3):
                    image+=list(target['x'][x]*f[0]-f[1]*source['x'][x])
                for y in range(4):
                    image+=list(target['y'][y]*f[1]-f[2]*source['y'][y])
                if c1:
                    d0[:,column]=s.Matrix(image)
                column+=1
    d1=s.zeros(c2,c1)
    column=0
    for typ,count,rows,cols in [('x',3,nd[1],ud[0]),('y',4,nd[2],ud[1])]:
        for arrow in range(count):
            for row in range(rows):
                for col in range(cols):
                    h=s.zeros(rows,cols)
                    h[row,col]=1
                    image=[]
                    for j in range(6):
                        term=s.zeros(nd[2],ud[0])
                        if typ=='x':
                            for y in range(4):
                                term+=rel[4*arrow+y,j]*target['y'][y]*h
                        else:
                            for x in range(3):
                                term+=rel[4*x+arrow,j]*h*source['x'][x]
                        image+=list(term)
                    if c2:
                        d1[:,column]=s.Matrix(image)
                    column+=1
    assert d1*d0 == s.zeros(c2,c0)
    r0,r1=rank(d0),rank(d1)
    return {'cochain_dimensions':[c0,c1,c2], 'ranks':[r0,r1],
            'ext_dimensions':[c0-r0,c1-r0-r1,c2-r1]}


def projectives(mu):
    return [
        {'d':[1,3,6],'x':[s.eye(3)[:,x] for x in range(3)],
         'y':[s.Matrix.hstack(*[mu[:,4*x+y] for x in range(3)]) for y in range(4)]},
        {'d':[0,1,4],'x':[s.zeros(1,0) for _ in range(3)],
         'y':[s.eye(4)[:,y] for y in range(4)]},
        {'d':[0,0,1],'x':[s.zeros(0,0) for _ in range(3)],
         'y':[s.zeros(1,0) for _ in range(4)]},
    ]


def injectives(mu):
    return [
        {'d':[1,0,0],'x':[s.zeros(0,1) for _ in range(3)],
         'y':[s.zeros(0,0) for _ in range(4)]},
        {'d':[3,1,0],'x':[s.eye(3)[x,:] for x in range(3)],
         'y':[s.zeros(0,1) for _ in range(4)]},
        {'d':[6,4,1],'x':[mu[:,4*x:4*(x+1)].T for x in range(3)],
         'y':[s.eye(4)[y,:] for y in range(4)]},
    ]


def check_morphism(source,target,maps):
    for i in range(3):
        assert maps[i].shape == (target['d'][i],source['d'][i])
    for x in range(3):
        assert maps[1]*source['x'][x] == target['x'][x]*maps[0]
    for y in range(4):
        assert maps[2]*source['y'][y] == target['y'][y]*maps[1]


def main():
    rel=s.Matrix(RELATION_COLUMNS)
    assert rank(rel)==6
    mu=quotient_columns(rel)
    assert mu.shape==(6,12)

    # K=<y0,y1>; R intersect X tensor K is spanned by the first two columns.
    phi=rel[[4*x+y for x in range(3) for y in [2,3]],:]
    assert rank(phi)==4 and phi[:,:2]==s.zeros(6,2)
    c=quotient_columns(phi)
    tangent_columns=[]
    for a in range(2):
        for b in range(2):
            derivative=s.zeros(6,2)
            for x in range(3):
                for j in range(2):
                    derivative[2*x+a,j]=-rel[4*x+b,j]
            tangent_columns.append(s.Matrix(list(c*derivative)))
    tangent=s.Matrix.hstack(*tangent_columns)
    assert tangent == s.Matrix([[0,-2,-1,0],[-2,-1,0,0],[-1,2,1,1],[2,0,1,-1]])
    assert tangent.det()==5

    # N=coker(P1^2 -> P0^2): x-coefficient matrix L.
    l=s.zeros(6,2)
    l[0,0]=l[4,0]=1
    l[1,1]=l[5,1]=1
    q1=quotient_columns(l)
    nx=[s.Matrix.hstack(*[q1[:,3*v+x] for v in range(2)]) for x in range(3)]
    old_y=[]
    for y in range(4):
        a=s.zeros(12,6)
        for v in range(2):
            for x in range(3):
                a[6*v:6*(v+1),3*v+x]=mu[:,4*x+y]
        old_y.append(a)
    presentation=s.Matrix.hstack(*[old_y[y]*l[:,i] for i in range(2) for y in range(4)])
    assert rank(presentation)==7
    second=s.zeros(8,1)
    second[0,0]=second[5,0]=1
    assert presentation*second==s.zeros(12,1)
    q2=quotient_columns(presentation)
    ny=[q2*a*right_inverse(q1) for a in old_y]
    n={'d':[2,4,5],'x':nx,'y':ny}

    # Q_w=P1/wP2 with w=y2, and a nonzero extension class v.
    w=s.Matrix([0,0,1,0])
    qy=quotient_columns(w)
    q={'d':[0,1,3],'x':[s.zeros(1,0) for _ in range(3)],
       'y':[qy[:,y] for y in range(4)]}
    assert rank(ny[2])==4
    v=ny[0]*nx[0]*s.Matrix([1,0])  # class of the path a0*x0*y0
    assert v == s.Matrix([0,0,1,0,0])
    assert rank(s.Matrix.hstack(ny[2],v))==5
    gquot=quotient_columns(s.Matrix.vstack(v,-w))
    gx=[s.Matrix.vstack(a,s.zeros(1,2)) for a in nx]
    gy=[]
    for y in range(4):
        block=s.Matrix.vstack(s.Matrix.hstack(ny[y],s.zeros(5,1)),
                              s.Matrix.hstack(s.zeros(4,4),s.eye(4)[:,y]))
        gy.append(gquot*block)
    g={'d':[2,5,8],'x':gx,'y':gy}

    inclusion=[s.eye(2),s.Matrix.vstack(s.eye(4),s.zeros(1,4)),gquot[:,:5]]
    projection=[s.zeros(0,2),s.Matrix([[0,0,0,0,1]]),
                qy*s.Matrix.hstack(s.zeros(4,5),s.eye(4))*right_inverse(gquot)]
    check_morphism(n,g,inclusion)
    check_morphism(g,q,projection)
    for i in range(3):
        assert projection[i]*inclusion[i] == s.zeros(q['d'][i],n['d'][i])
        assert rank(inclusion[i])==n['d'][i]
        assert rank(projection[i])==q['d'][i]

    # Explicit minimal projective maps for G at vertex 2.
    lift=s.Matrix.vstack(mu[:,0],s.zeros(6,1))
    g_first=s.Matrix.vstack(s.Matrix.hstack(presentation,lift),
                           s.Matrix.hstack(s.zeros(4,8),-w))
    g_second=s.Matrix.vstack(second,s.zeros(1,1))
    assert g_first*g_second==s.zeros(16,1)
    assert rank(g_first)==8 and rank(g_second)==1

    ps,ins=projectives(mu),injectives(mu)
    for u in [n,q,g]+ps+ins:
        validate_module(u,rel)
    tests={}
    expectations={}
    for j,i in enumerate(ins):
        tests[f'I{j}_to_N']=cochain(i,n,rel)
        tests[f'I{j}_to_Q']=cochain(i,q,rel)
        tests[f'I{j}_to_G']=cochain(i,g,rel)
        expectations[f'I{j}_to_N']=[0,0,[20,44,61][j]]
        expectations[f'I{j}_to_Q']=[0,0,[15,34,49][j]]
        expectations[f'I{j}_to_G']=[0,0,[35,78,110][j]]
    for j,p in enumerate(ps):
        tests[f'N_to_P{j}']=cochain(n,p,rel)
        tests[f'G_to_P{j}']=cochain(g,p,rel)
        expectations[f'N_to_P{j}']=[0,0,[2,2,1][j]]
        expectations[f'G_to_P{j}']=[0,[3,3,1][j],[2,2,1][j]]
    for name,source,target,expected in [
        ('N_to_N',n,n,[1,0,0]),('Q_to_N',q,n,[0,1,0]),
        ('N_to_Q',n,q,[0,0,1]),('G_to_G',g,g,[1,3,1]),
    ]:
        tests[name]=cochain(source,target,rel)
        expectations[name]=expected
    for name,expected in expectations.items():
        assert tests[name]['ext_dimensions']==expected,(name,tests[name],expected)

    euler=s.Matrix([[1,-3,6],[0,1,-4],[0,0,1]])
    f=euler.T.inv()*euler
    assert f*s.Matrix(n['d'])==s.Matrix([20,44,61])
    assert f*s.Matrix(q['d'])==s.Matrix([15,34,49])
    assert f*s.Matrix(g['d'])==s.Matrix([35,78,110])
    assert f.inv()*s.Matrix(n['d'])==s.Matrix([2,2,1])
    assert (s.Matrix(g['d']).T*euler*s.Matrix(g['d']))[0]==-1
    h,t=s.symbols('h t')
    c1=3*h
    c2=3*h**2+3*t
    c3=h**3+6*h*t
    porteous=s.expand(c2**2-c1*c3)
    assert porteous==6*h**4+9*t**2
    degree=6*2+9*1
    assert degree==21

    result={
        'status':'PASS','arithmetic':'exact rational matrices (python-flint and SymPy)',
        'coordinate_order':'x0*y0,...,x0*y3,x1*y0,...,x2*y3; column vectors; right modules',
        'relations':RELATION_COLUMNS,'quotient_mu':encoded(mu),
        'pencil':{'K_basis_indices':[0,1],'A_relation_columns':[0,1],
                  'quotient_rank':4,'normal_cokernel_map':encoded(c),
                  'tangent_matrix':encoded(tangent),'tangent_determinant':'5',
                  'porteous_class':str(porteous),'grassmann_integrals':{'h^4':2,'t^2':1},
                  'generic_degree':degree},
        'N':module_json(n),'Q':module_json(q),'G':module_json(g),
        'N_projective_presentation':{'x_matrix_L':encoded(l),
            'vertex2_first_differential':encoded(presentation),
            'vertex2_second_differential':encoded(second),'ranks':[7,1],
            'resolution':'0 -> P2 -> P1^2 -> P0^2 -> N -> 0'},
        'extension':{'w':encoded(w),'v_path':'first P0 generator times x0*y0',
            'v':encoded(v),'N_y_w_rank':4,
            'inclusion_N_G':[encoded(a) for a in inclusion],
            'projection_G_Q':[encoded(a) for a in projection],
            'G_vertex2_first_differential':encoded(g_first),
            'G_vertex2_second_differential':encoded(g_second),
            'G_resolution':'0 -> P2 -> P1^2 plus P2 -> P0^2 plus P1 -> G -> 0'},
        'hom_ext_tests':tests,
        'inverse_serre_matrix':encoded(f),
        'T1_Hom_G_dimension':5,'T1_Ext1_G_dimension':7,
        'scope':'A single rational witness certifies the nonempty open conditions used by the written generic proof. The degree-21 statement and generic simultaneous conclusions use that proof. No all-forward-power purity or finite filtration closure is asserted.'}
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    rendered=json.dumps(result,ensure_ascii=False,indent=2)+'\n'
    if args.output:
        args.output.write_text(rendered,encoding='utf-8')
    else:
        print(rendered,end='')


if __name__=='__main__':
    main()
