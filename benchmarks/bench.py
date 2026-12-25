"""10 bảng benchmark cho fatou-lab. Chạy: python3 -m benchmarks.bench"""
import cmath
import math
import time
from fractions import Fraction

from fatou.core import (C, F, F_quad, balanced, c_interval, c_scan, classify,
                        critical_points, f, fixed_points, g, grid_census,
                        iterate_exact, real_fate_f, real_fate_g,
                        reciprocal_increments, sensitivity_scan, tau_scan,
                        trajectory_ratio)


def table1_real_census():
    print("== 1. Census thực exact 1D (lưới k/20, k=-40..40) ==")
    for name, fate in (("f(z)=z+z^2+z^3", real_fate_f), ("g(w)=w-w^2+w^3", real_fate_g)):
        counts = {}
        for k in range(-40, 41):
            counts[fate(Fraction(k, 20))] = counts.get(fate(Fraction(k, 20)), 0) + 1
        print(f"  {name}: {counts}")


def table2_parabolic_rate():
    print("== 2. Tốc độ parabolic exact: hiệu u=-1/z từ z0=-1/2 ==")
    incs = reciprocal_increments(Fraction(-1, 2), 10)
    print(f"  hiệu exact đầu {float(incs[0]):.6f} -> hiệu thứ 10 {float(incs[-1]):.6f} (tiến về 1)")
    z, w = -0.5, 0.5
    for _ in range(2000):
        z, w = f(z), g(w)
    print(f"  float dài hạn: -2000*z_2000 = {-2000 * z:.6f}, 2000*w_2000 = {2000 * w:.6f} (đều tiến về 1)")


def table3_coupled_real():
    print("== 3. Hệ ghép trên đường thẳng thực: lưới z0 in (-1,0), w0 in (0,1) bước 0,01 ==")
    worst, total, n = (0, None), 0, 0
    for iw in range(1, 100):
        for iz in range(-99, 0):
            kind, t, _, _ = classify(iz / 100, iw / 100, steps=2000)
            assert kind == "esc", (iz, iw, kind)
            total += t
            n += 1
            if t > worst[0]:
                worst = (t, (iz / 100, iw / 100))
    print(f"  {n}/{n} thoát; thời gian thoát trung bình {total / n:.1f}, lâu nhất {worst}")


def table4_two_branches():
    print("== 4. Hai nhánh cân bằng z0 = +-i sqrt(c w0), w0=0,001 ==")
    for sign in (+1, -1):
        rows = trajectory_ratio(balanced(0.001, sign), 0.001, [100, 1000, 5000, 20000])
        print(f"  dấu {sign:+d}: " + "; ".join(
            f"n={n} n*w={nw:.4f} z/(i sqrt(cw))={r:.4f}" for n, nw, r in rows))


def table5_grid():
    print("== 5. Census lưới mặt phẳng z0 (81x81, 1500 bước) ==")
    for w0, radius in [(0.1, 1.0), (0.01, 0.5), (0.001, 0.2)]:
        print(f"  w0={w0} bán kính {radius}: {grid_census(w0, radius, 81)}")


def table6_sensitivity():
    print("== 6. Nhạy biên độ quanh cân bằng tại w0=0,1 (sqrt(c w0)=0,4969) ==")
    for a, kind, t in sensitivity_scan(
            [0.48, 0.49, 0.495, 0.4969, 0.497, 0.5, 0.51, 0.55, 0.6]):
        print(f"  a={a}: {kind} bước {t}")


def table7_tau():
    print("== 7. Quét pha thời gian chờ tau: w0=1/(100+i tau), nhánh + ==")
    for tau, kind, t, z in tau_scan(range(-100, 101, 10)):
        print(f"  tau={tau:+4d}: {kind} bước {t}" + (f" Im(z)={z.imag:+.4f}" if kind != "esc" else ""))


def table8_c_ablation():
    print("== 8. Ablation hệ số ghép c (w0=0,01, điểm đầu cân bằng) ==")
    for c, kind, t, _ in c_scan([0.01, 0.1, 0.5, 1, 2, C, 4, 6, 7, 8, 9]):
        print(f"  c={c:.4f}: {kind} bước {t}")
    kind, t, z, _ = classify(-math.sqrt(C * 0.01), 0.01, steps=3000, c=-C)
    print(f"  c=-pi^2/4, z0=-sqrt(|c| w0) thực: {kind} bước {t} z={z:.6f}")
    kind, t, z, _ = classify(-0.5, 0.1, steps=3000, c=0.0)
    print(f"  c=0 tách ghép, z0=-0,5 thực: {kind} bước {t} z={z:.6f}")


def table9_quad_ablation():
    print("== 9. Ablation bỏ số hạng bậc ba (z+z^2+cw, w-w^2) ==")
    for w0 in (0.1, 0.01, 0.001):
        for sign in (+1, -1):
            kind, t, z, _ = classify(balanced(w0, sign), w0, steps=3000, map_fn=F_quad)
            print(f"  w0={w0} dấu {sign:+d}: {kind} bước {t} z={z:.6f}")


def table10_fixed_critical():
    print("== 10. Điểm cố định, điểm tới hạn, đối xứng, khoảng c ==")
    for z, w in fixed_points():
        z2, w2 = F(z, w)
        print(f"  cố định z={z:.6f} w={w:.0f} sai số {abs(z2 - z) + abs(w2 - w):.2e}")
    zc, wc = critical_points()
    print(f"  tới hạn z: {zc}; w: {wc}")
    lo, hi = c_interval()
    print(f"  c trong [{float(lo):.8f}, {float(hi):.8f}] (exact Fraction từ chặn pi)")
    # đối xứng liên hợp: quỹ đạo của điểm liên hợp là liên hợp từng bước
    z, w = balanced(0.01 + 0.003j, +1), 0.01 + 0.003j
    za, wa, zb, wb = z, w, z.conjugate(), w.conjugate()
    for _ in range(50):
        za, wa = F(za, wa)
        zb, wb = F(zb, wb)
    print(f"  đối xứng liên hợp sau 50 bước: lệch {abs(zb - za.conjugate()):.2e}")
    print(f"  g(w) + f(-w) tại w=1/3 exact: {g(Fraction(1, 3)) + f(Fraction(-1, 3))}")


if __name__ == "__main__":
    start = time.time()
    for fn in (table1_real_census, table2_parabolic_rate, table3_coupled_real,
               table4_two_branches, table5_grid, table6_sensitivity, table7_tau,
               table8_c_ablation, table9_quad_ablation, table10_fixed_critical):
        fn()
    print(f"Tổng thời gian: {time.time() - start:.1f} giây")
