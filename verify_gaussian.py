"""Small independent checks of Gaussian SLDs and a passive Markov comparison."""
import cmath
import math


def transpose(m):
    return [list(row) for row in zip(*m)]


def mul(a,b):
    return [[sum(s*t for s,t in zip(row,col)) for col in zip(*b)] for row in a]


def sandwich(s,m):
    return mul(mul(s,m),transpose(s))


def solve(a,b):
    """A consistent singular linear system, with free variables set to zero."""
    aug=[row[:]+[x] for row,x in zip(a,b)]
    pivots=[]
    for col in range(len(a[0])):
        pos=len(pivots)
        if pos==len(aug):
            break
        row=max(range(pos,len(aug)),key=lambda i: abs(aug[i][col]))
        if abs(aug[row][col])<1e-12:
            continue
        aug[pos],aug[row]=aug[row],aug[pos]
        p=aug[pos][col]
        aug[pos]=[v/p for v in aug[pos]]
        for i in range(len(aug)):
            if i!=pos:
                coef=aug[i][col]
                aug[i]=[u-coef*v for u,v in zip(aug[i],aug[pos])]
        pivots.append(col)
    for row in aug[len(pivots):]:
        assert abs(row[-1])<1e-9
    x=[0.]*len(a[0])
    for row,j in enumerate(pivots):
        x[j]=aug[row][-1]
    return x


def diagonal(values):
    return [[v if i==j else 0. for j in range(len(values))] for i,v in enumerate(values)]


def qfi(v,derivative,mean_tangent):
    n=len(v)
    omega=[[float((i%2==0 and j==i+1)-(i%2==1 and j==i-1)) for j in range(n)] for i in range(n)]
    pairs=[(i,j) for i in range(n) for j in range(i,n)]
    columns=[]
    for i,j in pairs:
        basis=[[0.]*n for _ in range(n)]
        basis[i][j]=basis[j][i]=1.
        first=sandwich(v,basis)
        second=sandwich(omega,basis)
        columns.append([first[k][l]-second[k][l]/4 for k,l in pairs])
    g=solve(transpose(columns),[derivative[i][j] for i,j in pairs])
    linear=solve(v,mean_tangent)
    return (sum(x*y for x,y in zip(linear,mean_tangent))+
            sum(derivative[i][j]*a*(.5 if i==j else 1.) for (i,j),a in zip(pairs,g)))


def gaussian_checks():
    n1,n2=.4,.8
    v=diagonal([n1+.5]*2+[n2+.5]*2)
    dv=diagonal([.2]*2+[-.3]*2)
    dm=[.7,-.1,.4,.2]
    c,s=math.cosh(.64),math.sinh(.64)
    sym=[[c,0,s,0],[0,c,0,-s],[s,0,c,0],[0,-s,0,c]]
    new_v,new_dv=sandwich(sym,v),sandwich(sym,dv)
    new_dm=[sum(x*y for x,y in zip(row,dm)) for row in sym]
    total=qfi(new_v,new_dv,new_dm)
    exact=(.2**2/(n1*(n1+1))+.3**2/(n2*(n2+1))+
           sum(x*x for x in dm[:2])/(n1+.5)+sum(x*x for x in dm[2:])/(n2+.5))
    partial=qfi([r[:2] for r in new_v[:2]],[r[:2] for r in new_dv[:2]],new_dm[:2])
    assert abs(total-exact)<1e-10 and partial<total
    print(f"Correlated two-mode QFI {total:.10f}, independent Williamson answer {exact:.10f}; "
          f"only first mode {partial:.10f}.")
    pure=qfi(diagonal([.5,.5]),diagonal([-1.,1.]),[0.,0.])
    assert abs(pure-2.)<1e-12
    measures=[]
    for t in (0.,.001):
        measures.append(qfi(diagonal([.5+t*t]*2),diagonal([2*t]*2),[0.,0.]))
    assert measures[0]==0. and abs(measures[1]-4/(1+.001**2))<1e-8
    print(f"Pure squeezing tangent QFI {pure:g}. Thermal opening n=t^2: "
          f"QFI at 0 is {measures[0]:g}, at .001 is {measures[1]:.8f}.")


def transfer(a,b,q,theta,time):
    # Closed matrix exponential of the physical two-mode device.
    root=cmath.sqrt(-q*q+b*theta-theta*theta)
    sh=time if root==0 else cmath.sinh(root*time)/root
    return math.exp(-a*time)*(cmath.cosh(root*time)+1j*q*sh)


def sensitivity(a,b,q,time):
    n=256
    def integrand(t):
        span=time-t
        return cmath.exp(1j*q*t)*(span if q==0 else math.sin(q*span)/q)
    quad=(integrand(0)+integrand(time)+sum((4 if j%2 else 2)*integrand(time*j/n)
                                            for j in range(1,n)))*time/(3*n)
    return b*math.exp(-a*time)*quad


def markov_checks():
    a=.8
    b=2*a
    time=1.3
    photons=2.
    ep=4*photons*a*a*math.exp(-2*a*time)*time**4
    # Finite difference of a closed exponential vs Duhamel quadrature.
    errors=[]
    for q in (0.,.1,.8,1.7,-2.1):
        g=sensitivity(a,b,q,time)
        step=1e-5
        fd=(transfer(a,b,q,step,time)-transfer(a,b,q,-step,time))/(2*step)
        errors.append(abs(g-fd))
        value=4*photons*abs(g)**2
        if q==0:
            assert abs(value-ep)<1e-12
        else:
            assert value<ep
        print(f"q={q:+.1f}: accessible coherent QFI {value:.9f}")
    qmin=.8
    u=min(1.,qmin*time/2)
    bound=ep*((1+3*math.sin(u)/u)/4)**2
    assert 4*photons*abs(sensitivity(a,b,qmin,time))**2<=bound<ep
    assert max(errors)<2e-8
    print(f"Derivative discrepancy {max(errors):.2e}. Certified QFI supremum upper bound "
          f"for |q| >= {qmin}: {bound:.9f}; EP {ep:.9f}.")


def counting_information(a,b,q,time,n):
    # Differentiate each count probability from the full perturbed exponential.
    def probabilities(theta):
        eta=abs(transfer(a,b,q,theta,time))**2
        return [math.comb(n,k)*eta**k*(1-eta)**(n-k) for k in range(n+1)]
    step=1e-4
    nominal=probabilities(0.)
    values=[probabilities(j*step) for j in (-2,-1,1,2)]
    slopes=[(x-8*y+8*z-w)/(12*step) for x,y,z,w in zip(*values)]
    return sum(d*d/p for d,p in zip(slopes,nominal))


def all_probe_checks():
    a,b,time=.8,1.6,1.3
    loss=1-math.exp(-2*a*time)
    ep_fi=4*2*abs(sensitivity(a,b,0.,time))**2/loss
    for q in (0.,.1,.8,1.7,-2.1):
        bound=4*2*abs(sensitivity(a,b,q,time))**2/loss
        count=counting_information(a,b,q,time,2)
        assert count<=bound+2e-10
        if q==0:
            assert abs(count-ep_fi)<2e-10
        else:
            assert bound<ep_fi
        print(f"N=2, q={q:+.1f}: photon-counting FI {count:.9f}; "
              f"all-probe upper bound {bound:.9f}.")
    energy=2.375
    flagged=(3-energy)*counting_information(a,b,0.,time,2)+(energy-2)*counting_information(a,b,0.,time,3)
    assert abs(flagged-energy*ep_fi/2)<2e-10
    print(f"Flagged mixture at N={energy}: count FI {flagged:.9f}, "
          f"bound {energy*ep_fi/2:.9f}.")


if __name__=="__main__":
    gaussian_checks()
    markov_checks()
    all_probe_checks()
    print("PASS")
