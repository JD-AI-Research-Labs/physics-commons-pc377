"""Verify the finite-time passive two-mode pulse example using only stdlib."""

import cmath
import math


KAPPA = 1.0
ETA = 0.6
SPEED = 0.9
DECAY = (KAPPA + ETA) / 2
TIME = 3.0


def sensitivity(t, detuning):
    factor = ETA * SPEED * math.exp(-DECAY*t)
    if detuning == 0:
        return factor * (t + KAPPA**2*t**3/6)
    x = detuning*t
    if abs(x) < 0.02:
        signal = t*(1-x*x/6+x**4/120-x**6/5040)
        higher = t**3*(1/6-x*x/60+x**4/1680-x**6/90720)
    else:
        signal = math.sin(x) / detuning
        higher = (math.sin(x)-x*math.cos(x)) / (2*detuning**3)
    return factor * (signal + KAPPA**2*higher)


def physical_cross_response(t, detuning, parameter):
    vtheta = SPEED*parameter
    root = cmath.sqrt(-detuning**2 + 1j*KAPPA*vtheta - vtheta**2)
    exponential_factor = t if root == 0 else cmath.sinh(root*t)/root
    return ETA * math.exp(-DECAY*t) * (KAPPA+1j*vtheta) * exponential_factor


def optimized_information(detuning, count):
    step = TIME/count
    kernel = [step*sensitivity(i*step, detuning) for i in range(count)]
    pulse = [1/math.sqrt(count)] * count
    for _ in range(35):
        averaged = [sum(kernel[t-i]*pulse[i] for i in range(t))
                    for t in range(count)]
        adjoint = [sum(kernel[t-i]*averaged[t] for t in range(i+1, count))
                   for i in range(count)]
        norm = math.sqrt(sum(x*x for x in adjoint))
        pulse = [x/norm for x in adjoint]
    return 4*sum(x*x for x in averaged)


def main():
    for d in (0, 0.08, 0.7, 2):
        delta = 1e-5
        times = [(i+0.5)*TIME/200 for i in range(200)]
        exact_pulse = sum(sensitivity(t, d) for t in times)*TIME/200
        derivatives = [(physical_cross_response(t,d,delta)
                        -physical_cross_response(t,d,-delta))/(2*delta)
                       for t in times]
        assert abs(sum(derivatives)*TIME/200-1j*exact_pulse)<2e-8
    print("Finite difference of full perturbed constant-pulse response: 4 checks")
    for count in (60, 120, 240):
        info = [optimized_information(d,count) for d in (0,0.08,0.7,2)]
        assert info[0] > info[1] > info[2] > info[3] > 0
        print(f"{count:3d} time cells, optimized QFI/N for d=0,.08,.7,2: "
              + ", ".join(f"{v:.7f}" for v in info))


if __name__ == "__main__":
    main()
