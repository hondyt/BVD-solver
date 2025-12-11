import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


class WENO5:
    def __init__(self, a):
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

    def flux(self, u):
        return u*self.a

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

    def rk3_step(self, u_bar, dt, dx):
        k1 = self.compute_rhs(u_bar, dx)
        u1 = u_bar + k1*dt

        k2 = self.compute_rhs(u1, dx)
        u2 = 0.75*u_bar + 0.25*u1 + 0.25*k2*dt

        k3 = self.compute_rhs(u2, dx)
        return (1.0/3.0)*u_bar + (2.0/3.0)*u2 + (2.0/3.0)*k3*dt


def apply_periodic_bc(u):
    u[0:3] = u[-6:-3]   # 左端に右端のデータをコピー
    u[-3:] = u[3:6]     # 右端に左端のデータをコピー
    return u


if __name__ == "__main__":
    OUTPUT_DIR = "/Users/hondashoki/Desktop/BVD/code"
    print("1:sin wave 2:step func")
    value = int(sys.stdin.readline().strip())

    if value == 1:
        a = 1.0
        nx = 200
        x = np.linspace(0, 2*np.pi, nx)
        dx = x[1] - x[0]
        dt = 0.4 * dx / abs(a)

        u = np.sin(x)
        u = np.concatenate([u[-3:], u, u[:3]])

        weno = WENO5(a)
        tmax = 8*np.pi / a

        t = 0.0
        while t < tmax:
            u = apply_periodic_bc(u)
            u = weno.rk3_step(u, dt, dx)
            t += dt

        plt.plot(x, np.sin(x - a*tmax), 'k--', label='Exact')
        plt.plot(x, u[3:-3], 'r', label='WENO5')
        plt.legend()
        plt.savefig(f"{OUTPUT_DIR}/WENO_sin.jpg")
        plt.show()

    elif value == 2:
        a = 1.0
        nx = 200
        x = np.linspace(0, 2*np.pi, nx)
        dx = x[1] - x[0]
        dt = 0.4 * dx / abs(a)

        u = np.where(x < np.pi, 1.0, 0.0)
        u = np.concatenate([u[-3:], u, u[:3]])

        weno = WENO5(a)
        tmax = 2*np.pi / a

        t = 0.0
        while t < tmax:
            u = apply_periodic_bc(u)
            u = weno.rk3_step(u, dt, dx)
            t += dt

        exact = np.where(np.mod(x - a*tmax, 2*np.pi) < np.pi, 1.0, 0.0)

        plt.figure(figsize=(8, 4))
        plt.plot(x, exact, 'k--', label='Exact')
        plt.plot(x, u[3:-3], 'r', label='WENO5')
        plt.title("Step Function Advection (Discontinuous)")
        plt.xlabel("x")
        plt.ylabel("u")
        plt.legend()
        plt.grid(True)
        plt.savefig(f"{OUTPUT_DIR}/WENO_step.jpg")
        plt.show()
