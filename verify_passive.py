"""Passive scattering QFI. Independent direct complex scattering in stdlib Python."""
from math import cos, sin, sqrt
from cmath import sqrt as csqrt


def adj(a):
    return [list(row) for row in zip(*[[v.conjugate() for v in row] for row in a])]


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def add(a,b,factor=1):
    return [[x+factor*y for x,y in zip(ar,br)] for ar,br in zip(a,b)]


def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def inv(a):
    n=len(a)
    m=[list(x)+e for x,e in zip(a,identity(n))]
    for j in range(n):
        best=max(range(j,n),key=lambda l:abs(m[l][j]))
        m[j],m[best]=m[best],m[j]
        pivot=m[j][j]
        assert abs(pivot)>1e-14
        m[j]=[x/pivot for x in m[j]]
        for k in range(n):
            if k!=j:
                mult=m[k][j]
                m[k]=[x-mult*y for x,y in zip(m[k],m[j])]
    return [row[n:] for row in m]


def scattering(heff,c,v,w,signal=0):
    shifted=add(heff,v,signal)
    g=inv([[w*(i==j)-val for j,val in enumerate(row)] for i,row in enumerate(shifted)])
    b=mm(g,adj(c))
    return add(identity(len(c)),mm(c,b),-1j), b


def check(heff,c,v,w):
    s,b=scattering(heff,c,v,w)
    h=2e-6
    plus,_=scattering(heff,c,v,w,h)
    minus,_=scattering(heff,c,v,w,-h)
    ds=[[val/(2*h) for val in row] for row in add(plus,minus,-1)]
    direct=mm(adj(s),ds)
    direct=[[1j*val for val in row] for row in direct]
    q=mm(adj(b),mm(v,b))
    err=max(abs(x-y) for r1,r2 in zip(direct,q) for x,y in zip(r1,r2))
    unity=add(mm(adj(s),s),identity(len(s)),-1)
    assert max(abs(val) for row in unity for val in row)<1e-12
    assert err<2e-8
    return q,mm(adj(b),b),err


def cascade(n,gamma,detunings):
    return [[detunings[i]-1j*gamma if i==j else -2j*gamma if i>j else 0
             for j in range(n)] for i in range(n)]


def main():
    gamma=v=1.0
    signal=[[0,0],[0,v]]
    port=[[2*sqrt(gamma),0]]
    print("Fixed reciprocal dimer: amplitude linewidth gamma=1, signal strength v=1.")
    for g in (1,1.0001,1.1,sqrt(2),2,3):
        heff=[[-2j*gamma,g],[g,0]]
        w=sqrt(max(0,g*g-2*gamma**2))
        q,dwell,err=check(heff,port,signal,w)
        value=4*q[0][0].real**2
        maximum=(4*gamma*v/g**2 if g<=sqrt(2)*gamma else v*g*g/(gamma*(g*g-gamma*gamma)))
        assert abs(value-4*maximum**2)<1e-11
        assert value<=64 and (g==1 or value<64)
        print(f"  g={g:.7f}  optimal |w|={w:.7f}  QFI/photon={value:.9f}  derivative error={err:.2e}")
    for n in (2,3,4,7):
        c=[[sqrt(2*gamma)]*n]
        u=[(-1)**i/sqrt(n) for i in range(n)]
        vmat=[[v*a*b for b in u] for a in u]
        hmat=cascade(n,gamma,[0]*n)
        q,t,err=check(hmat,c,vmat,0)
        fi=4*q[0][0].real**2
        assert abs(fi-16*n*n)<1e-10
        assert abs(t[0][0]-2*n)<1e-12
        hsplit=cascade(n,gamma,[0.25*i for i in range(n)])
        q2,t2,_=check(hsplit,c,vmat,0.12*n)
        dwell_sum=sum(2/((0.12*n-0.25*i)**2+1) for i in range(n))
        assert abs(t2[0][0]-dwell_sum)<1e-12
        loss=(0.125*(n-1))**2
        separated_bound=(1-loss/(n*(1+loss)))**2
        assert (q2[0][0].real/(2*n))**2<separated_bound<1
        print(f"  EP order {n}: QFI/photon={fi:.8f}, direct derivative error={err:.2e}, split QFI/photon={4*q2[0][0].real**2:.8f}")
    # Two independent vacuum ports: determinant pole trace and operational Loewner bounds.
    heff=[[0.4-1.6j,0.75+0.12j],[0.75-0.12j,-0.23-1.1j]]
    c=[[sqrt(3.2),0],[0,sqrt(2.2)]]
    vmat=[[0.55,0.35j],[-0.35j,-0.55]]
    w=-0.14
    q,t,err=check(heff,c,vmat,w)
    tr=heff[0][0]+heff[1][1]
    det=heff[0][0]*heff[1][1]-heff[0][1]*heff[1][0]
    poles=[(tr+sgn*csqrt(tr*tr-4*det))/2 for sgn in (1,-1)]
    trt=sum(t[i][i] for i in range(2)).real
    spectral=sum(-2*z.imag/abs(w-z)**2 for z in poles)
    assert abs(trt-spectral)<1e-12
    fors=0
    for i in range(17):
        for j in range(23):
            p=[cos(i/16),sin(i/16)*complex(cos(j),sin(j))]
            expected=lambda a:sum(p[m].conjugate()*a[m][n]*p[n] for m in range(2) for n in range(2)).real
            assert abs(expected(q))<=sqrt(0.55**2+0.35**2)*expected(t)+1e-14
            fors+=1
    print(f"  two-port check: {fors} calibrated inputs, time-delay trace error={abs(trt-spectral):.2e}, signal derivative error={err:.2e}")


if __name__=="__main__":
    main()
