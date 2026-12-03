"""Finite-time monitored force sensing. Standard library only."""

import math
import random


def cholesky_quadratic(cov, derivative):
    """Return d^T cov^-1 d from the Cholesky factor of a positive covariance."""
    size = len(cov)
    lower = [[0.0] * size for _ in range(size)]
    transformed = []
    for i in range(size):
        for j in range(i + 1):
            entry = cov[i][j] - sum(lower[i][k] * lower[j][k] for k in range(j))
            lower[i][j] = math.sqrt(entry) if j == i else entry / lower[j][j]
        transformed.append((derivative[i] - sum(lower[i][k] * transformed[k] for k in range(i))) / lower[i][i])
    return sum(value**2 for value in transformed)


def kernel_and_signal(kappa, duration, count):
    """Exact OU kernel and constant-force signal projected onto normalized time bins."""
    step = duration / count
    if kappa == 0:
        return ([[step] * count for _ in range(count)],
                [(i + 0.5) * step ** 1.5 for i in range(count)])
    loss = -math.expm1(-kappa * step)
    scale = kappa**2 * step
    bins = [[(2 * (kappa * step - loss) if i == j else
              math.exp(-kappa * (abs(i - j) - 1) * step) * loss**2) / scale
             for j in range(count)] for i in range(count)]
    drive = [(step - math.exp(-kappa*i*step) * loss / kappa) / (kappa * math.sqrt(step))
             for i in range(count)]
    return bins, drive


def output_qfi(lq, lp, kernel, drive, beta, phase_only=False):
    root = math.sqrt(2)
    u = [root * lq.real, root * lq.imag]
    v = [root * lp.real, root * lp.imag]
    ports = [1] if phase_only else [0, 1]
    modes = [(i, p) for i in range(len(drive)) for p in ports]
    derivative = [-beta * drive[i] * v[p] for i, p in modes]
    covariance = [[0.5 * (int(i == j and p == q) + kernel[i][j] * (u[p] * u[q] + v[p] * v[q]))
                   for j, q in modes] for i, p in modes]
    return cholesky_quadratic(covariance, derivative)


def occupation(lq, lp, kappa, duration):
    """Integrate the full zero-force Langevin covariance with fourth-order RK."""
    ell = [lq, lp]
    drift = [[-kappa * int(i == j) for j in range(4)] for i in range(4)]
    diffusion = [[kappa * int(i == j) for j in range(4)] for i in range(4)]
    for j in range(2):
        for k in range(2):
            cross = ell[j].conjugate() * ell[k]
            drift[2+j][k] -= cross.imag
            diffusion[2+j][2+k] += cross.real
    cov = [0.5 * int(i == j) for i in range(4) for j in range(4)]

    def derivative(v):
        return [diffusion[i][j] + sum(drift[i][s] * v[4*s+j] + v[4*i+s] * drift[j][s] for s in range(4))
                for i in range(4) for j in range(4)]

    step = duration / 250
    for _ in range(250):
        k1 = derivative(cov)
        k2 = derivative([v + step*a/2 for v, a in zip(cov, k1)])
        k3 = derivative([v + step*a/2 for v, a in zip(cov, k2)])
        k4 = derivative([v + step*a for v, a in zip(cov, k3)])
        cov = [v + step*(a+2*b+2*c+d)/6 for v, a, b, c, d in zip(cov,k1,k2,k3,k4)]
    return (sum(cov[5*i] for i in range(4)) - 2) / 2


def main():
    gamma, alpha, duration, count = 0.7, 1.1, 2.4, 20
    root = math.sqrt(2*gamma)
    beta = math.sqrt(2)*alpha
    ep, reference = (root, 1j*root), (0, (1+1j)*root)
    rng = random.Random(377)
    for kappa in [0, 0.31]:
        kernel, drive = kernel_and_signal(kappa, duration, count)
        ep_qfi = output_qfi(*ep, kernel, drive, beta)
        ref_qfi = output_qfi(*reference, kernel, drive, beta)
        fixed_ep = output_qfi(*ep, kernel, drive, beta, phase_only=True)
        fixed_ref = output_qfi(*reference, kernel, drive, beta, phase_only=True)
        assert abs(ep_qfi - fixed_ep) < 1e-10 and abs(fixed_ep - fixed_ref) < 1e-10
        assert ref_qfi > ep_qfi
        random_values = []
        for _ in range(40):
            lq, lp = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(2)]
            factor = math.sqrt(4*gamma / (abs(lq)**2 + abs(lp)**2))
            random_values.append(output_qfi(lq*factor, lp*factor, kernel, drive, beta))
        assert max(random_values) < ref_qfi
        numbers = [occupation(*model, kappa, duration) for model in [ep, reference]]
        if kappa:
            base = gamma * -math.expm1(-2*kappa*duration) / kappa
            extra = (gamma/kappa)**2 * (1-(1+2*kappa*duration)*math.exp(-2*kappa*duration))
        else:
            base, extra = 2*gamma*duration, 2*(gamma*duration)**2
            for norm, qfi in [(4*gamma, ep_qfi), (8*gamma, ref_qfi)]:
                continuum = 2*beta**2*norm * (duration**3/3 - norm*duration**4/(4*(1+norm*duration)))
                projection_loss = 2*beta**2*norm*duration**3/(12*count**2)
                assert abs(continuum - qfi - projection_loss) < 1e-10
                print(f"kappa=0 continuous-time QFI (squared gain {norm:.3g}): {continuum:.9f}")
        assert abs(numbers[0] - base - extra) < 2e-8 and abs(numbers[1] - base) < 2e-8
        print(f"kappa={kappa:g}, {count} bins: EP/diagonal QFI {ep_qfi:.9f}/{ref_qfi:.9f}, "
              f"fixed phase difference {abs(fixed_ep-fixed_ref):.2e}")
        print(f"  40 sampled couplings: largest QFI {max(random_values):.9f}")
        print(f"  occupations EP/diagonal {numbers[0]:.9f}/{numbers[1]:.9f}, "
              f"monitored zero-force photons in both {2*gamma*duration:.9f}")


if __name__ == "__main__":
    main()
