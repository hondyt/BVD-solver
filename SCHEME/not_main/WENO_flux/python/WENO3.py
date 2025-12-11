import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


class Base_solver():
    def __init__(self, gamma):
        self.gamma = gamma

    def compute_rhs(self, u_bar, dx):
        raise NotImplementedError

    def rk3_step(self, u_bar, dt, dx):
        k1 = self.compute_rhs(u_bar, dx)
        u1 = u_bar + k1*dt

        k2 = self.compute_rhs(u1, dx)
        u2 = 0.75*u_bar + 0.25*u1 + 0.25*k2*dt

        k3 = self.compute_rhs(u2, dx)
        return (1.0/3.0)*u_bar + (2.0/3.0)*u2 + (2.0/3.0)*k3*dt

# --- WENO3 修正版（置き換え） ---


class WENO3:
    def __init__(self):
        self.g1 = 1.0/3.0
        self.g2 = 2.0/3.0
        self.eps = 1e-6
        self.beta_max = 1e12  # beta の上限（必要に応じて調整）
        self.tiny = 1e-16

    def left_calculation(self, u_bar: np.ndarray, i: int):
        # u_bar は小さい stencil (長さ 3 or 4) を想定
        u1 = -0.5*u_bar[i-1] + 1.5*u_bar[i]
        u2 = 0.5*u_bar[i] + 0.5*u_bar[i+1]

        beta1 = (u_bar[i-1]-u_bar[i])**2
        beta2 = (u_bar[i]-u_bar[i+1])**2

        # 安定化：beta を制限
        beta1 = np.minimum(beta1, self.beta_max)
        beta2 = np.minimum(beta2, self.beta_max)

        t1 = self.g1 / ((self.eps + beta1)**2)
        t2 = self.g2 / ((self.eps + beta2)**2)

        tsum = t1 + t2 + self.tiny
        w1 = t1 / tsum
        w2 = t2 / tsum

        # 数値不安定なら線形重みに戻す
        if not np.isfinite(w1) or not np.isfinite(w2):
            w1, w2 = self.g1, self.g2

        return w1 * u1 + w2 * u2

    def right_calculation(self, u_bar: np.ndarray, i: int):
        u1 = 1.5*u_bar[i] - 0.5*u_bar[i+1]
        u2 = 0.5*u_bar[i+1] + 0.5*u_bar[i+2]

        beta1 = (u_bar[i+1]-u_bar[i])**2
        beta2 = (u_bar[i+2]-u_bar[i+1])**2

        beta1 = np.minimum(beta1, self.beta_max)
        beta2 = np.minimum(beta2, self.beta_max)

        t1 = self.g2 / ((self.eps + beta1)**2)
        t2 = self.g1 / ((self.eps + beta2)**2)

        tsum = t1 + t2 + self.tiny
        w1 = t1 / tsum
        w2 = t2 / tsum

        if not np.isfinite(w1) or not np.isfinite(w2):
            w1, w2 = self.g2, self.g1

        return w1*u1 + w2*u2


class EulerSolver(Base_solver, WENO3):
    def __init__(self, gamma):
        Base_solver.__init__(self, gamma)
        WENO3.__init__(self)

    def primitive_to_conservative(self, rho, u, p):
        E = p/(self.gamma - 1.0) + 0.5*rho*u**2
        return np.array([rho, rho*u, E])

    def conservative_to_primitive(self, U):
        # U: shape (3, N) or (3,)
        # 要素がスカラーの場合にも対応
        rho = U[0].copy()
        rho = np.where(np.isfinite(rho), rho, 1e-12)   # inf/NaN を防ぐ
        rho = np.maximum(rho, 1e-12)                   # 下限を設定

        # U[1] may be inf/NaN; protect division
        u = U[1] / rho
        u = np.where(np.isfinite(u), u, 0.0)

        # エネルギーから圧力を計算（負圧対策）
        p = (self.gamma - 1.0) * (U[2] - 0.5 * rho * u**2)
        p = np.where(np.isfinite(p), p, 1e-12)
        p = np.maximum(p, 1e-12)

        return rho, u, p
    # def conservative_to_primitive(self, U):
    #     rho = U[0]
    #     rho = np.maximum(rho, 1e-12)
    #     u = U[1]/rho
    #     p = (self.gamma - 1)*(U[2]-0.5*U[0]*u**2)
    #     p = np.maximum(p, 1e-12)
    #     return rho, u, p

    def conservative_to_avg_state(self, U):
        rho, u, p = self.conservative_to_primitive(U)
        c = np.sqrt(self.gamma * p / rho)
        H = (U[2] + p) / rho
        c = np.maximum(c, 1e-8)

        return rho, u, p, c, H

    # def flux(self, U):
    #     rho, u, p = self.conservative_to_primitive(U)
    #     F1 = rho * u
    #     F2 = rho * u ** 2 + p
    #     F3 = (U[2] + p) * u

    #     return np.array([F1, F2, F3])

    def flux(self, U):
        rho, u, p = self.conservative_to_primitive(U)
        F1 = rho * u
        # F2 は rho*u^2 + p（数値的に大きくならないよう p クリップ済み）
        F2 = rho * u ** 2 + p

        # F3 = (E + p) * u だが E=U[2] が大きい場合を保護
        E = U[2]
        E_safe = np.where(np.isfinite(E), E, 0.0)
        # 負や極大を防ぐ（任意に上限を設定）
        E_safe = np.maximum(E_safe, 0.0)
        F3 = (E_safe + p) * u

        # 最後に非有限の検査
        F = np.array([F1, F2, F3])
        F[~np.isfinite(F)] = 0.0
        return F

    def get_right_eigenvectors(self, rho, u, c, H):
        u2_half = 0.5 * u * u
        R = np.zeros((3, 3))

        R[0, 0] = 1.0
        R[1, 0] = u - c
        R[2, 0] = H - u * c

        R[0, 1] = 1.0
        R[1, 1] = u
        R[2, 1] = u2_half

        R[0, 2] = 1.0
        R[1, 2] = u + c
        R[2, 2] = H + u * c

        return R

    def get_left_eigenvectors(self, rho, u, c, H):
        L = np.zeros((3, 3))
        gm1 = self.gamma - 1.0
        c2 = c * c

        L[0, 0] = (gm1 * u * u) / (2.0 * c2) + u / (2.0 * c)
        L[0, 1] = -(gm1 * u / (2.0 * c2) + 1.0 / (2.0 * c))
        L[0, 2] = gm1 / (2.0 * c2)

        L[1, 0] = 1.0 - (gm1 * u * u) / c2
        L[1, 1] = (gm1 * u) / c2
        L[1, 2] = -gm1 / c2

        L[2, 0] = (gm1 * u * u) / (2.0 * c2) - u / (2.0 * c)
        L[2, 1] = -(gm1 * u / (2.0 * c2) - 1.0 / (2.0 * c))
        L[2, 2] = gm1 / (2.0 * c2)

        return L

    def compute_roe_average(self, U_L: np.ndarray, U_R: np.ndarray):
        rho_L, u_L, p_L, c_L, H_L = self.conservative_to_avg_state(U_L)
        rho_R, u_R, p_R, c_R, H_R = self.conservative_to_avg_state(U_R)

        sqrt_rho_L = np.sqrt(rho_L)
        sqrt_rho_R = np.sqrt(rho_R)
        denom = sqrt_rho_L + sqrt_rho_R

        u_tilde = (sqrt_rho_L * u_L + sqrt_rho_R * u_R) / denom
        H_tilde = (sqrt_rho_L * H_L + sqrt_rho_R * H_R) / denom

        c_tilde_sq = (self.gamma - 1) * (H_tilde - 0.5 * u_tilde * u_tilde)
        c_tilde = np.sqrt(max(c_tilde_sq, 1e-12))  # ゼロ除算や負の値を防ぐ

        rho_tilde = 1.0  # ダミー値、または sqrt_rho_L * sqrt_rho_R の平均などを計算しても良いが、ここでは不要

        return rho_tilde, u_tilde, H_tilde, c_tilde

    def numerical_flux_HLL(self, U_L: np.ndarray, U_R: np.ndarray):
        # 入力検査：非有限値があればフォールバック
        if not (np.all(np.isfinite(U_L)) and np.all(np.isfinite(U_R))):
            F_L = self.flux(np.where(np.isfinite(U_L), U_L, 0.0))
            F_R = self.flux(np.where(np.isfinite(U_R), U_R, 0.0))
            return 0.5 * (F_L + F_R)

        rho_L, u_L, p_L = self.conservative_to_primitive(U_L)
        rho_R, u_R, p_R = self.conservative_to_primitive(U_R)

        # 安全な音速計算
        c_L = np.sqrt(np.maximum(self.gamma * p_L / rho_L, 1e-12))
        c_R = np.sqrt(np.maximum(self.gamma * p_R / rho_R, 1e-12))

        # 波速推定 — 必要なら上限をクリップ
        S_L = min(u_L - c_L, u_R - c_R)
        S_R = max(u_L + c_L, u_R + c_R)

        # 波速が NaN/inf の場合フォールバック
        if not np.isfinite(S_L) or not np.isfinite(S_R):
            F_L = self.flux(U_L)
            F_R = self.flux(U_R)
            return 0.5 * (F_L + F_R)

        # 安全のため波速に上限（任意：大きすぎる場合は限定）
        max_allowed_speed = 1e6
        S_L = np.clip(S_L, -max_allowed_speed, max_allowed_speed)
        S_R = np.clip(S_R, -max_allowed_speed, max_allowed_speed)

        F_L = self.flux(U_L)
        F_R = self.flux(U_R)

        # denom が小さい場合の処理
        denom = S_R - S_L
        if np.abs(denom) < 1e-12:
            return 0.5 * (F_L + F_R)

        # 通常ケース：HLL 形式
        # ただし計算中に非有限が出たらフォールバック
        F = (S_R * F_L - S_L * F_R + S_L * S_R * (U_R - U_L)) / denom
        if not np.all(np.isfinite(F)):
            return 0.5 * (F_L + F_R)

        return F

    # def numerical_flux_HLL(self, U_L: np.ndarray, U_R: np.ndarray):
    #     rho_L, u_L, p_L = self.conservative_to_primitive(U_L)
    #     rho_R, u_R, p_R = self.conservative_to_primitive(U_R)

    #     c_L = np.sqrt(self.gamma * p_L / rho_L)
    #     c_R = np.sqrt(self.gamma * p_R / rho_R)

    #     S_L = min(u_L - c_L, u_R - c_R)
    #     S_R = max(u_L + c_L, u_R + c_R)

    #     F_L = self.flux(U_L)
    #     F_R = self.flux(U_R)

    #     F = np.zeros(3)

    #     if S_L >= 0.0:
    #         F = F_L
    #     elif S_R <= 0.0:
    #         F = F_R
    #     else:
    #         denom = S_R - S_L
    #         if np.abs(denom) < 1e-12:
    #             F = 0.5 * (F_L + F_R)
    #         else:
    #             F = (S_R * F_L - S_L * F_R + S_L * S_R * (U_R - U_L)) / denom

    #     return F

    # def compute_rhs(self, U_bar, dx):
    #     N_total = U_bar.shape[1]
    #     rhs = np.zeros_like(U_bar)

    #     for i in range(2, N_total - 2):

    #         U_i = U_bar[:, i]
    #         U_ip1 = U_bar[:, i+1]
    #         _, u_tilde_ip1_2, H_tilde_ip1_2, c_tilde_ip1_2 = self.compute_roe_average(
    #             U_i, U_ip1)

    #         L_ip1_2 = self.get_left_eigenvectors(
    #             1.0, u_tilde_ip1_2, c_tilde_ip1_2, H_tilde_ip1_2)
    #         R_ip1_2 = self.get_right_eigenvectors(
    #             1.0, u_tilde_ip1_2, c_tilde_ip1_2, H_tilde_ip1_2)

    #         # U->V
    #         V_ip1_2 = np.dot(L_ip1_2, U_bar[:, i-1:i+3])

    #         # WENO
    #         V_minus_ip1_2 = np.zeros(3)
    #         V_plus_ip1_2 = np.zeros(3)
    #         for j in range(3):
    #             V_minus_ip1_2[j] = self.left_calculation(V_ip1_2[j, :], 1)
    #             V_plus_ip1_2[j] = self.right_calculation(V_ip1_2[j, :], 1)

    #         # V->U
    #         U_L_recon_ip1_2 = np.dot(R_ip1_2, V_minus_ip1_2)
    #         U_R_recon_ip1_2 = np.dot(R_ip1_2, V_plus_ip1_2)
    #         F_plus = self.numerical_flux_HLL(U_L_recon_ip1_2, U_R_recon_ip1_2)

    #         U_im1 = U_bar[:, i-1]
    #         _, u_tilde_im1_2, H_tilde_im1_2, c_tilde_im1_2 = self.compute_roe_average(
    #             U_im1, U_i)

    #         L_im1_2 = self.get_left_eigenvectors(
    #             1.0, u_tilde_im1_2, c_tilde_im1_2, H_tilde_im1_2)
    #         R_im1_2 = self.get_right_eigenvectors(
    #             1.0, u_tilde_im1_2, c_tilde_im1_2, H_tilde_im1_2)

    #         V_im1_2 = np.dot(L_im1_2, U_bar[:, i-2:i+2])

    #         # WENO
    #         V_minus_im1_2 = np.zeros(3)
    #         V_plus_im1_2 = np.zeros(3)
    #         for j in range(3):
    #             V_minus_im1_2[j] = self.left_calculation(V_im1_2[j, :], 1)
    #             V_plus_im1_2[j] = self.right_calculation(V_im1_2[j, :], 1)

    #         # V->U
    #         U_L_recon_im1_2 = np.dot(R_im1_2, V_minus_im1_2)
    #         U_R_recon_im1_2 = np.dot(R_im1_2, V_plus_im1_2)
    #         F_minus = self.numerical_flux_HLL(U_L_recon_im1_2, U_R_recon_im1_2)

    #         # --- RHS の計算 ---
    #         rhs[:, i] = -(F_plus - F_minus) / dx

    #     return rhs

    def compute_rhs(self, U_bar, dx):
        N_total = U_bar.shape[1]
        rhs = np.zeros_like(U_bar)

        for i in range(2, N_total - 2):
            # ----------------------------
            # i+1/2（右側界面）の計算
            # ----------------------------
            U_i = U_bar[:, i]
            U_ip1 = U_bar[:, i + 1]

            # Roe平均・固有ベクトル
            _, u_tilde_ip1_2, H_tilde_ip1_2, c_tilde_ip1_2 = self.compute_roe_average(
                U_i, U_ip1)
            L_ip1_2 = self.get_left_eigenvectors(
                1.0, u_tilde_ip1_2, c_tilde_ip1_2, H_tilde_ip1_2)
            R_ip1_2 = self.get_right_eigenvectors(
                1.0, u_tilde_ip1_2, c_tilde_ip1_2, H_tilde_ip1_2)

            # 特徴空間に変換 (U→V)
            U_slice = U_bar[:, i - 1:i + 3]  # 3x4 stencil
            V_ip1_2 = np.dot(L_ip1_2, U_slice)

            # --- WENO再構築（正規化付き） ---
            V_minus_ip1_2 = np.zeros(3)
            V_plus_ip1_2 = np.zeros(3)
            for j in range(3):
                stencil = V_ip1_2[j, :]
                max_abs = np.maximum(np.max(np.abs(stencil)), 1e-12)
                stencil_scaled = stencil / max_abs

                v_minus_scaled = self.left_calculation(stencil_scaled, 1)
                v_plus_scaled = self.right_calculation(stencil_scaled, 1)

                V_minus_ip1_2[j] = v_minus_scaled * max_abs
                V_plus_ip1_2[j] = v_plus_scaled * max_abs

            # 逆変換 (V→U)
            U_L_recon_ip1_2 = np.dot(R_ip1_2, V_minus_ip1_2)
            U_R_recon_ip1_2 = np.dot(R_ip1_2, V_plus_ip1_2)

            # 数値流束
            F_plus = self.numerical_flux_HLL(U_L_recon_ip1_2, U_R_recon_ip1_2)

            # ----------------------------
            # i-1/2（左側界面）の計算
            # ----------------------------
            U_im1 = U_bar[:, i - 1]
            _, u_tilde_im1_2, H_tilde_im1_2, c_tilde_im1_2 = self.compute_roe_average(
                U_im1, U_i)
            L_im1_2 = self.get_left_eigenvectors(
                1.0, u_tilde_im1_2, c_tilde_im1_2, H_tilde_im1_2)
            R_im1_2 = self.get_right_eigenvectors(
                1.0, u_tilde_im1_2, c_tilde_im1_2, H_tilde_im1_2)

            # 特徴空間に変換
            U_slice2 = U_bar[:, i - 2:i + 2]
            V_im1_2 = np.dot(L_im1_2, U_slice2)

            V_minus_im1_2 = np.zeros(3)
            V_plus_im1_2 = np.zeros(3)
            for j in range(3):
                stencil = V_im1_2[j, :]
                max_abs = np.maximum(np.max(np.abs(stencil)), 1e-12)
                stencil_scaled = stencil / max_abs

                v_minus_scaled = self.left_calculation(stencil_scaled, 1)
                v_plus_scaled = self.right_calculation(stencil_scaled, 1)

                V_minus_im1_2[j] = v_minus_scaled * max_abs
                V_plus_im1_2[j] = v_plus_scaled * max_abs

            # 逆変換
            U_L_recon_im1_2 = np.dot(R_im1_2, V_minus_im1_2)
            U_R_recon_im1_2 = np.dot(R_im1_2, V_plus_im1_2)
            F_minus = self.numerical_flux_HLL(U_L_recon_im1_2, U_R_recon_im1_2)

            # ----------------------------
            # RHS 計算
            # ----------------------------
            rhs[:, i] = -(F_plus - F_minus) / dx

            # --- NaN / Inf 保護（局所的チェック） ---
            if not np.all(np.isfinite(rhs[:, i])):
                rhs[:, i] = 0.0

        # ----------------------------
        # 全体の NaN チェック
        # ----------------------------
        if not np.all(np.isfinite(rhs)):
            rhs[~np.isfinite(rhs)] = 0.0

        return rhs


def apply_bc_U(U):
    ng = 2
    U[:, :ng] = np.tile(U[:, ng:ng+1], (1, ng))
    U[:, -ng:] = np.tile(U[:, -ng-1:-ng], (1, ng))
    return U


if __name__ == "__main__":
    OUTPUT_DIR = "/Users/hondashoki/Desktop/BVD/code"
    print("1:Sod Problem 2:Lax Problem")
    value = int(sys.stdin.readline().strip())

    gamma = 1.4
    nx = 32
    x_min, x_max = 0.0, 1.0
    x = np.linspace(x_min, x_max, nx)
    dx = x[1] - x[0]
    CFL = 0.4
    ng = 2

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

    solver = EulerSolver(gamma)

    rho = np.where(x < x0, rho_L, rho_R)
    u = np.where(x < x0, u_L, u_R)
    p = np.where(x < x0, p_L, p_R)

    U = np.zeros((3, nx+2*ng))
    for i in range(nx):
        U[:, i+ng] = solver.primitive_to_conservative(rho[i], u[i], p[i])

    t = 0.0
    t_end = 0.2 if value == 1 else 0.16

    while t < t_end:
        print(t)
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
    plt.suptitle(f"{title} (WENO3) at t = {t_end} (nx={nx})")
    plt.tight_layout()

    save_name = f"Sod_WENO_t{t_end}_nx{nx}.jpg" if value == 1 else f"Lax_WENO_t{t_end}_nx{nx}.jpg"
    plt.savefig(f"{OUTPUT_DIR}/{save_name}")
    plt.show()
