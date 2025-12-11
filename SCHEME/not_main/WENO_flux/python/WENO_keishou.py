import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


class Base_solver():
    def __init__(self, a):
        self.a = a

    def flux(self, u):
        return u*self.a

    def compute_rhs(self, u_bar, dx):
        raise NotImplementedError

    def rk3_step(self, u_bar, dt, dx):
        k1 = self.compute_rhs(u_bar, dx)
        u1 = u_bar + k1*dt

        k2 = self.compute_rhs(u1, dx)
        u2 = 0.75*u_bar + 0.25*u1 + 0.25*k2*dt

        k3 = self.compute_rhs(u2, dx)
        return (1.0/3.0)*u_bar + (2.0/3.0)*u2 + (2.0/3.0)*k3*dt


class WENO5(Base_solver):
    def __init__(self, a):
        Base_solver.__init__(self, a)
        self.g1 = 1.0/10.0
        self.g2 = 3.0/5.0
        self.g3 = 3.0/10.0
        self.eps = 1e-6
        self.a = a

    def left_calculation(self, u_bar: list, i: int):
        u1 = (1.0/3.0)*u_bar[i-2] - (7.0/6.0)*u_bar[i-1] + (11.0/6.0)*u_bar[i]
        u2 = -(1.0/6.0)*u_bar[i-1] + (5.0/6.0)*u_bar[i] + (1.0/3.0)*u_bar[i+1]
        u3 = (1.0/3.0)*u_bar[i] + (5.0/6.0)*u_bar[i+1] - (1.0/6.0)*u_bar[i+2]

        beta1 = (13.0/12.0)*(u_bar[i-2]-2*u_bar[i-1]+u_bar[i])**2 + \
            (1.0/4.0)*(u_bar[i-2] - 4*u_bar[i-1]+3*u_bar[i])**2
        beta2 = (13.0/12.0)*(u_bar[i-1]-2*u_bar[i]+u_bar[i+1]
                             )**2 + (1.0/4.0)*(u_bar[i-1] - u_bar[i+1])**2
        beta3 = (13.0/12.0)*(u_bar[i]-2*u_bar[i+1]+u_bar[i+2])**2 + \
            (1.0/4.0)*(3*u_bar[i] - 4*u_bar[i+1]+u_bar[i+2])**2

        t1 = self.g1/((self.eps + beta1)*(self.eps + beta1))
        t2 = self.g2/((self.eps + beta2)*(self.eps + beta2))
        t3 = self.g3/((self.eps + beta3)*(self.eps + beta3))

        tsum = t1 + t2 + t3
        self.w1 = t1/tsum
        self.w2 = t2/tsum
        self.w3 = t3/tsum

        return self.w1 * u1 + self.w2 * u2 + self.w3 * u3

    def right_calculation(self, u_bar: list, i: int):
        u1 = -1/6*u_bar[i+1] + 5/6*u_bar[i+2] + 1/3*u_bar[i+3]
        u2 = 1/3*u_bar[i] + 5/6*u_bar[i+1] - 1/6*u_bar[i+2]
        u3 = 11/6*u_bar[i-1] - 7/6*u_bar[i] + 1/3*u_bar[i+1]

        beta1 = (13/12)*(u_bar[i+1]-2*u_bar[i+2]+u_bar[i+3])**2 + \
                (1/4)*(u_bar[i+1]-4*u_bar[i+2]+3*u_bar[i+3])**2
        beta2 = (13/12)*(u_bar[i]-2*u_bar[i+1]+u_bar[i+2])**2 + \
                (1/4)*(u_bar[i]-u_bar[i+2])**2
        beta3 = (13/12)*(u_bar[i-1]-2*u_bar[i]+u_bar[i+1])**2 + \
                (1/4)*(3*u_bar[i-1]-4*u_bar[i]+u_bar[i+1])**2

        t1 = self.g1 / (self.eps + beta1)**2
        t2 = self.g2 / (self.eps + beta2)**2
        t3 = self.g3 / (self.eps + beta3)**2

        tsum = t1 + t2 + t3
        w1 = t1 / tsum
        w2 = t2 / tsum
        w3 = t3 / tsum

        return w1*u1 + w2*u2 + w3*u3

    def numerical_flux(self, u_minus, u_plus):
        alpha = abs(self.a)
        f_plus = 0.5 * (self.flux(u_minus) + alpha*u_minus)
        f_minus = 0.5 * (self.flux(u_plus) - alpha*u_plus)

        return f_plus + f_minus

    def compute_rhs(self, u_bar, dx):
        N = len(u_bar)
        rhs = np.zeros_like(u_bar)
        for i in range(2, N-3):
            u_minus = self.left_calculation(u_bar, i)
            u_plus = self.right_calculation(u_bar, i)
            f_plus = self.numerical_flux(u_minus, u_plus)

            u_minus_pre = self.left_calculation(u_bar, i-1)
            u_plus_pre = self.right_calculation(u_bar, i-1)
            f_minus = self.numerical_flux(u_minus_pre, u_plus_pre)

            rhs[i] = -(f_plus - f_minus)/dx

        return rhs


class EulerSolver(Base_solver):
    def __init__(self, a, gamma):
        super().__init__(a)
        self.gamma = gamma

    def primitive_to_conservative(self, rho, u, p):
        E = p/(self.gamma - 1.0) + 0.5*rho*u**2
        return np.array([rho, rho*u, E])

    def conservative_to_primitive(self, U):
        rho = U[0]
        u = U[1]/rho
        p = (self.gamma - 1)*(U[2]-0.5*U[0]*u**2)

        return rho, u, p

    def flux(self, U):
        rho, u, p = self.conservative_to_primitive(U)
        F1 = rho * u
        F2 = rho * u ** 2 + p
        F3 = (U[2] + p) * u

        return np.array([F1, F2, F3])


class WENO_Euler(WENO5, EulerSolver):
    def __init__(self, gamma):
        WENO5.__init__(self, 0.0)
        EulerSolver.__init__(self, 0.0, gamma)

    def numerical_flux_Euler(self, U_minus, U_plus):
        rho_m, u_m, p_m = self.conservative_to_primitive(U_minus)
        rho_p, u_p, p_p = self.conservative_to_primitive(U_plus)

        F_minus = self.flux(U_minus)
        F_plus = self.flux(U_plus)

        c_m = np.sqrt(max(self.gamma * p_m / rho_m, 0.0))
        c_p = np.sqrt(max(self.gamma * p_p / rho_p, 0.0))

        alpha = max(abs(u_m) + c_m, abs(u_p) + c_p)
        return 0.5 * (F_minus + F_plus) - 0.5 * alpha * (U_plus - U_minus)

    def compute_rhs(self, U_bar, dx):
        N = U_bar.shape[1]
        rhs = np.zeros_like(U_bar)
        for i in range(2, N-3):
            U_minus = np.zeros(3)
            U_plus = np.zeros(3)
            U_minus_pre = np.zeros(3)
            U_plus_pre = np.zeros(3)
            for j in range(3):
                U_minus[j] = self.left_calculation(U_bar[j, :], i)
                U_plus[j] = self.right_calculation(U_bar[j, :], i)
                U_minus_pre[j] = self.left_calculation(U_bar[j, :], i-1)
                U_plus_pre[j] = self.right_calculation(U_bar[j, :], i-1)

            F_plus = self.numerical_flux_Euler(U_minus, U_plus)
            F_minus = self.numerical_flux_Euler(U_minus_pre, U_plus_pre)

            rhs[:, i] = -(F_plus - F_minus)/dx

        return rhs


def apply_bc_U(U):
    ng = 3
    # 左端コピー
    U[:, :ng] = np.tile(U[:, ng:ng+1], (1, ng))
    # 右端コピー
    U[:, -ng:] = np.tile(U[:, -ng-1:-ng], (1, ng))
    return U


if __name__ == "__main__":
    OUTPUT_DIR = "/Users/hondashoki/Desktop/BVD/code"
    print("1:Sod Problem 2:Lax Problem")
    value = int(sys.stdin.readline().strip())

    gamma = 1.4
    nx = 64
    x_min, x_max = 0.0, 1.0
    x = np.linspace(x_min, x_max, nx)
    dx = x[1] - x[0]
    CFL = 0.4
    ng = 3

    if value == 1:
        # Sod shock tube
        rho_L, u_L, p_L = 1.0, 0.0, 1.0
        rho_R, u_R, p_R = 0.125, 0.0, 0.1
        x0 = 0.5

    elif value == 2:
        # Lax problem
        rho_L, u_L, p_L = 0.445, 0.698, 3.528
        rho_R, u_R, p_R = 0.5, 0.0, 0.571
        x0 = 0.5

    else:
        sys.exit("Invalid input")

    solver = WENO_Euler(gamma)

    rho = np.where(x < x0, rho_L, rho_R)
    u = np.where(x < x0, u_L, u_R)
    p = np.where(x < x0, p_L, p_R)

    U = np.zeros((3, nx+2*ng))
    for i in range(nx):
        U[:, i+ng] = solver.primitive_to_conservative(rho[i], u[i], p[i])

    t = 0.0
    t_end = 0.2 if value == 1 else 0.16

    while t < t_end:
        U = apply_bc_U(U)
        rho, u, p = solver.conservative_to_primitive(U[:, :])
        rho_safe = np.maximum(rho, 1e-12)  # ρの下限
        p_safe = np.maximum(p, 1e-12)      # 圧力の下限
        u_safe = U[1] / rho_safe

        c = np.sqrt(gamma * p_safe / rho_safe)
        dt = CFL * dx / np.max(np.abs(u_safe[ng:-ng]) + c[ng:-ng])

        if t + dt > t_end:
            dt = t_end - t

        U = solver.rk3_step(U, dt, dx)
        t += dt

    rho, u, p = solver.conservative_to_primitive(U[:, :])

    rho = np.maximum(rho[ng:-ng], 1e-12)
    p = np.maximum(p[ng:-ng], 1e-12)
    u = U[1, ng:-ng] / rho

    plt.subplot(3, 1, 1)
    plt.plot(x, rho, 'r', label='WENO-Euler')
    plt.ylabel('Density')
    plt.grid()
    plt.legend()

    plt.subplot(3, 1, 2)
    plt.plot(x, u, 'b')
    plt.ylabel('Velocity ($u$)')
    plt.grid()

    plt.subplot(3, 1, 3)
    plt.plot(x, p, 'g')
    plt.ylabel('Pressure')
    plt.xlabel('x')
    plt.grid()

    title = "Sod Shock Tube" if value == 1 else "Lax Shock Tube"
    plt.suptitle(f"{title} (WENO5) at t = {t_end} (nx={nx})")
    plt.tight_layout()

    save_name = f"Sod_WENO_t{t_end}_nx{nx}.jpg" if value == 1 else f"Lax_WENO_t{t_end}_nx{nx}.jpg"
    plt.savefig(f"{OUTPUT_DIR}/{save_name}")
    plt.show()
