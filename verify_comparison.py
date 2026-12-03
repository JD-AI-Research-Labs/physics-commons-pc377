"""Check the SLD witness and the unconstrained signal-calibration counterexample."""

import cmath
import math


def inner(a, b):
    return sum(x*y for x,y in zip(a,b))


def witness(r, tangent, scalar, vector):
    return (2*inner(tangent,vector) - scalar**2 - inner(vector,vector)
            - 2*scalar*inner(r,vector))


def test_sld():
    r, dr = (0.25,-0.43,0.12), (0.7,-0.2,0.19)
    mixed = 1-inner(r,r)
    c = inner(r,dr)/mixed
    expected = inner(dr,dr) + mixed*c*c
    scalar = -c
    vector = [p+c*q for p,q in zip(dr,r)]
    assert abs(expected-witness(r,dr,scalar,vector)) < 1e-14
    for i in range(-10,11):
        trial = [u+(j+1)*i/14 for j,u in enumerate(vector)]
        assert witness(r,dr,scalar+i/12,trial) <= expected+1e-14
    print(f"mixed-qubit observable certificate agrees with analytic QFI {expected:.8f}")


def state_propagator(t, signal, gain, coupling):
    k1,k2 = 2.4,0.8
    left = -k1/2 - 1j*gain*signal
    right = -k2/2
    center, difference = (left+right)/2,(left-right)/2
    w = cmath.sqrt(difference**2-coupling**2)
    factor = t if abs(w)==0 else cmath.sinh(w*t)/w
    return cmath.exp(center*t)*(cmath.cosh(w*t)+difference*factor)


def information(gain, coupling):
    horizon,count=1.5,1200
    step = horizon/count
    epsilon = 1e-6
    derivative = 0j
    info = 0.
    for j in range(count):
        t = (j+0.5)*step
        h = (state_propagator(t,epsilon,gain,coupling)
             -state_propagator(t,-epsilon,gain,coupling))/(2*epsilon)
        amplitude_step = -2.4*h*step/math.sqrt(horizon)
        info += 4*abs(derivative+amplitude_step/2)**2*step
        derivative += amplitude_step
    return info


def main():
    test_sld()
    critical = (2.4-0.8)/4
    ep=information(1,critical)
    ordinary=information(1,0.7)
    amplified=information(3,0.7)
    assert amplified > ep and abs(amplified/ordinary-9)<1e-8
    print(f"fixed calibration finite pulse QFI: EP {ep:.8f}, ordinary {ordinary:.8f}")
    print(f"uncalibrated ordinary gain 3: {amplified:.8f}, ratio {amplified/ordinary:.6f}")
    mean=1.
    for m in (3,30,300):
        variance=(mean/m)*m*m-mean**2
        assert 4*variance==4*mean*(m-mean)
    print("lossless phase at mean energy 1: QFI 8, 116 and 1196 for cutoffs 3, 30 and 300")


if __name__=="__main__":
    main()
