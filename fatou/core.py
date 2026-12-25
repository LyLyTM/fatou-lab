"""Lab quy mô nhỏ cho ánh xạ đa thức F(z,w) = (z+z^2+z^3 + c w, w-w^2+w^3),
c = pi^2/4, lấy cảm hứng từ arXiv:2612.38229 (chỉ đọc abstract).

Ba lớp kiểm chứng:
- exact trên đường thẳng thực bằng Fraction (phân loại basin 1D, tốc độ parabolic);
- số học phức float cho hệ ghép (hai nhánh cân bằng z ~ +-i sqrt(c w));
- ablation hệ số c, bỏ số hạng bậc ba, quét pha thời gian chờ tau.
Thư viện chuẩn thuần.
"""
import cmath
import math
from fractions import Fraction

C = math.pi ** 2 / 4.0  # hệ số ghép của bài báo; sqrt(C) = pi/2


def f(z):
    """Thành phần z khi không ghép: z + z^2 + z^3 (parabolic tại 0, hút từ phía âm thực)."""
    return z + z * z + z ** 3


def g(w):
    """Thành phần w độc lập: w - w^2 + w^3 = -f(-w) (parabolic tại 0, hút từ phía dương thực)."""
    return w - w * w + w ** 3


def F(z, w, c=C):
    return f(z) + c * w, g(w)


def F_quad(z, w, c=C):
    """Ablation bỏ số hạng bậc ba."""
    return z + z * z + c * w, w - w * w


# ---------- 1D thực exact ----------
def real_fate_f(z):
    """Phân loại exact quỹ đạo thực của f: f(z)-z = z^2(1+z), f đơn điệu tăng
    (f' = 1+2z+3z^2 > 0 mọi z thực). Basin của 0 là (-1, 0]; -1 là điểm cố định
    đẩy (f'(-1)=2); ngoài [-1,0] thoát ra vô cùng."""
    if z == 0:
        return "zero"
    if z == -1:
        return "fixed-1"
    if -1 < z < 0:
        return "to-zero"
    return "escape"


def real_fate_g(w):
    """g(w) = -f(-w) nên basin của 0 là [0, 1); 1 cố định đẩy; ngoài thoát."""
    if w == 0:
        return "zero"
    if w == 1:
        return "fixed-1"
    if 0 < w < 1:
        return "to-zero"
    return "escape"


def iterate_exact(map_fn, x, steps):
    """Lặp exact bằng Fraction; trả danh sách quỹ đạo (kể cả điểm đầu)."""
    orbit = [x]
    for _ in range(steps):
        x = map_fn(x)
        orbit.append(x)
    return orbit


def reciprocal_increments(z0, steps):
    """Với z0 trong (-1,0): u_n = -1/z_n, trả các hiệu u_{n+1}-u_n exact (Fraction).
    Tốc độ parabolic: hiệu tiến về 1, nên z_n ~ -1/n."""
    orbit = iterate_exact(f, z0, steps)
    return [Fraction(-1, 1) / orbit[i + 1] + Fraction(1, 1) / orbit[i]
            for i in range(steps)]


# ---------- hệ ghép phức ----------
def classify(z, w, steps=3000, c=C, map_fn=F, esc=10.0):
    """Lặp hệ ghép; trả (loại, bước, z, w).
    'esc' khi |z| hoặc |w| vượt ngưỡng thoát; hết bước mà chưa thoát thì
    phân loại theo dấu phần ảo của z cuối ('pos'/'neg'/'real')."""
    for i in range(steps):
        z, w = map_fn(z, w, c)
        if abs(z) > esc or abs(w) > esc:
            return ("esc", i, z, w)
    if z.imag > 1e-9:
        kind = "pos"
    elif z.imag < -1e-9:
        kind = "neg"
    else:
        kind = "real"
    return (kind, steps, z, w)


def balanced(w0, sign=+1, c=C):
    """Điểm đầu cân bằng z0 = sign * i * sqrt(c w0): tại đó z^2 + c w = 0,
    hai số hạng dẫn đầu của bước z triệt tiêu nhau."""
    return sign * 1j * cmath.sqrt(c * w0)


def trajectory_ratio(z0, w0, marks, c=C):
    """Lặp tới các mốc trong marks; tại mỗi mốc trả (n, n*w_n, z_n/(i sqrt(c w_n)))."""
    z, w = z0, w0
    out = []
    mark_set = set(marks)
    for n in range(1, max(marks) + 1):
        z, w = F(z, w, c)
        if n in mark_set:
            out.append((n, n * w, z / (1j * cmath.sqrt(c * w))))
    return out


def grid_census(w0, radius, n_grid, steps=1500, c=C):
    """Census lưới vuông z0 trong [-radius, radius]^2 tại w0 cố định.
    Trả dict đếm loại + thời gian thoát lớn nhất."""
    counts = {"esc": 0, "pos": 0, "neg": 0, "real": 0}
    max_esc_time = 0
    for ix in range(n_grid):
        for iy in range(n_grid):
            z0 = (-radius + 2 * radius * ix / (n_grid - 1)
                  + 1j * (-radius + 2 * radius * iy / (n_grid - 1)))
            kind, t, _, _ = classify(z0, w0, steps=steps, c=c)
            counts[kind] += 1
            if kind == "esc":
                max_esc_time = max(max_esc_time, t)
    counts["max_esc_time"] = max_esc_time
    return counts


def tau_scan(taus, base=100, steps=3000, c=C):
    """Quét pha thời gian chờ: w0 = 1/(base + i tau), z0 cân bằng nhánh +.
    1/w_n ~ n + const nên tau là phần ảo của hằng số chờ. Trả list (tau, loại, bước)."""
    out = []
    for tau in taus:
        w0 = 1.0 / (base + 1j * tau)
        kind, t, z, _ = classify(balanced(w0, +1, c), w0, steps=steps, c=c)
        out.append((tau, kind, t, z))
    return out


def c_scan(cs, w0=0.01, steps=3000):
    """Ablation hệ số ghép: điểm đầu cân bằng theo từng c (c>0), trả (c, loại, bước)."""
    out = []
    for c in cs:
        z0 = 1j * math.sqrt(c * w0) if c > 0 else 0.0
        kind, t, z, _ = classify(z0, w0, steps=steps, c=c)
        out.append((c, kind, t, z))
    return out


def sensitivity_scan(amplitudes, w0=0.1, steps=3000, c=C):
    """z0 = i*a quét biên độ quanh điểm cân bằng sqrt(c w0); trả (a, loại, bước)."""
    return [(a,) + classify(1j * a, w0, steps=steps, c=c)[:2] for a in amplitudes]


# ---------- điểm cố định / điểm tới hạn ----------
def fixed_points():
    """Điểm cố định của F: w thuộc {0,1}; w=0 cho z thuộc {0,-1};
    w=1 cho z^3+z^2+c=0 (một nghiệm thực, hai nghiệm phức liên hợp)."""
    lo, hi = -2.0, 0.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if mid ** 3 + mid ** 2 + C > 0:
            hi = mid
        else:
            lo = mid
    z_real = (lo + hi) / 2
    # z^3+z^2+c = (z-z_real)(z^2 + p z + q): p = 1+z_real, q = -c/z_real
    p = 1 + z_real
    q = -C / z_real
    disc = cmath.sqrt(p * p - 4 * q)
    return [(0j, 0j), (-1 + 0j, 0j), (z_real + 0j, 1 + 0j),
            ((-p + disc) / 2, 1 + 0j), ((-p - disc) / 2, 1 + 0j)]


def critical_points():
    """det DF = f'(z) g'(w); f'(z)=1+2z+3z^2=0 tại z=(-1+-i sqrt2)/3,
    g'(w)=1-2w+3w^2=0 tại w=(1+-i sqrt2)/3."""
    s = math.sqrt(2)
    return ([complex(-1, s) / 3, complex(-1, -s) / 3],
            [complex(1, s) / 3, complex(1, -s) / 3])


def c_interval():
    """Khoảng exact cho c = pi^2/4 từ 3.1415 < pi < 3.1416 (Fraction)."""
    lo = Fraction(31415, 10000) ** 2 / 4
    hi = Fraction(31416, 10000) ** 2 / 4
    return lo, hi
