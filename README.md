# fatou-lab

Động lực học của ánh xạ đa thức hai biến

```
F(z, w) = (z + z² + z³ + (π²/4)·w,  w − w² + w³)
```

Lấy cảm hứng từ bài báo *A Bounded Fatou Component with Non-Locally Connected Boundary for a Regular Polynomial Endomorphism of ℂ²* (Duomao Du, arXiv:2612.38229, nộp 23/12/2026). Lab này **chỉ đọc abstract**: khẳng định của tác giả (hai thành phần Fatou bất biến hoàn toàn, bị chặn, iterates hội tụ địa phương đều về (0,0), biên chung không liên thông địa phương tại mọi điểm của parabolic basin trên đường bất biến w = 0, chứng minh qua hai parabolic passage và điều khiển pha bằng thời gian chờ) chưa được tái lập ở đây. Toàn bộ số liệu dưới đây là census/mô phỏng độc lập quy mô nhỏ, kiểm chứng được bằng code trong repo. Abstract cho trọn công thức nên mô hình không phải tự định nghĩa.

## Cách làm

- **Exact trên đường thẳng thực** bằng `Fraction`: phân loại basin 1D, tốc độ parabolic. (Lưu ý vận hành: quỹ đạo exact của đa thức bậc 3 phình số nguyên rất nhanh nên chỉ lặp exact ít bước; dài hạn dùng float.)
- **Số học phức float** cho hệ ghép: điểm đầu cân bằng `z₀ = ±i√(c·w₀)`, census lưới mặt phẳng z₀, quét pha thời gian chờ τ, ablation hệ số ghép c và số hạng bậc ba.
- Phân loại quỹ đạo: thoát khi `|z|` hoặc `|w|` vượt 10; còn lại phân theo dấu phần ảo của z cuối sau số bước cho trước. Đây là phân loại số học hữu hạn bước, không phải chứng nhận thuộc thành phần Fatou.

## Phát hiện chính

- **1D thực giải trọn vẹn**: `f(z) − z = z²(1+z)` và `f' = 1+2z+3z² > 0` mọi z thực, nên basin thực của 0 cho f là đúng `(−1, 0]`, điểm cố định −1 đẩy (`f'(−1) = 2`), ngoài `[−1, 0]` thoát ra vô cùng. `g(w) = −f(−w)` (kiểm exact) nên basin của g là `[0, 1)`, 1 đẩy. Census lưới k/20: mỗi phía 19 điểm về 0, 60 thoát, 2 điểm cố định. Tốc độ parabolic: hiệu `u_{n+1} − u_n` với `u = −1/z` tăng đơn điệu 0,6667 → 0,9894 sau 10 bước exact (tiến về 1), nên `z_n ~ −1/n`, `w_n ~ 1/n` (float: `2000·w₂₀₀₀ = 0,999458`).
- **Ghép nối giết chết hội tụ thực**: với c = π²/4 > 0, mọi điểm đầu thực `z₀ ∈ (−1, 0)`, `w₀ ∈ (0, 1)` trên lưới bước 0,01 (9.801 điểm) đều thoát, trung bình chỉ 3,0 bước, lâu nhất 25 bước tại (−0,99; 0,01). Lực ép `c·w_n ~ c/n` không summable đẩy z qua 0 rồi thoát — hai thành phần Fatou hội tụ về (0,0) trong abstract do đó **không** chạm đường thẳng thực ở phía w > 0; chúng là hiện tượng phức thật sự. Đường bất biến w = 0 thì giữ nguyên basin (−1, 0) của f.
- **Hai nhánh cân bằng phức**: cân bằng hai số hạng dẫn đầu `z² + c·w ≈ 0` cho `z ≈ ±i√(c·w)`. Từ `z₀ = ±i√(c·w₀)`, w₀ = 0,001, tỉ số `z_n/(i√(c·w_n))` bám ±1 trong sai số vài phần trăm tới n = 20.000 (0,9864 − 0,0197i tại mốc cuối) và `n·w_n → 1` chậm do hằng số chờ `1/w₀ = 1000`. Hai dấu là hai ứng viên số học cho hai thành phần Fatou của abstract, đối xứng liên hợp exact (lệch 0,00e+00 sau 50 bước).
- **Basin lưới co giãn theo w₀**: census 81×81 mặt phẳng z₀ — w₀ = 0,1, bán kính 1: chỉ 28 + 28 điểm hai nhánh so 6.505 thoát; w₀ = 0,01, bán kính 0,5: 1.856 + 1.856 so 2.849 thoát; w₀ = 0,001, bán kính 0,2: 2.832 + 2.832 so 897 thoát. Hai nhánh luôn bằng nhau từng điểm (đối xứng liên hợp), thời gian thoát tối đa 424–567 bước — biên rất "dính".
- **Nhạy biên độ cực đoan tại w₀ = 0,1**: `z₀ = i·a` với a = 0,49 hội tụ nhánh +, a = 0,495 thoát sau 81 bước, a = 0,4969 (điểm cân bằng) hội tụ nhưng **sang nhánh −**, a = 0,5 thoát sau 17 bước. Cửa sổ hội tụ quanh cân bằng hẹp và không đơn điệu — bóng dáng số học của biên không liên thông địa phương.
- **Pha thời gian chờ điều khiển kết cục** (đúng cơ chế abstract mô tả): `w₀ = 1/(100 + iτ)`, z₀ cân bằng nhánh +. τ ≤ 10: giữ nhánh +; τ = 20..50: thoát; τ = 60 và 100: **đổi sang nhánh −**; τ = 70..90: thoát. Chỉ đổi phần ảo của hằng số chờ đã lật được nhánh đích.
- **Ablation hệ số c** (w₀ = 0,01, điểm đầu cân bằng theo c): hội tụ nhánh + với mọi c từ 0,01 tới 6 (kể cả c = π²/4), thoát từ c = 7 — ngưỡng nằm trong (6, 7]. Đổi dấu c = −π²/4: nhánh cân bằng trở thành thực `z₀ = −√(|c|w₀)` và hội tụ thực về 0 — dấu của c quyết định nhánh nằm trên trục ảo hay trục thực. c = 0 tách ghép, hội tụ thực bình thường.
- **Số hạng bậc ba chịu lực ở thang vừa**: bỏ z³/w³, điểm cân bằng thoát sau 26 bước (w₀ = 0,1), 172 bước (0,01), 2.360 bước (0,001); chỉ từ w₀ = 0,0001 mới giữ được 3.000 bước. Bản bậc ba giữ được mọi thang đã thử — số hạng bậc ba không phải trang trí.
- **Cấu trúc**: 5 điểm cố định — (0,0), (−1,0), và w = 1 với z ≈ −1,779335 hoặc 0,389668 ± 1,111241i (sai số kiểm < 1,4e-15). Điểm tới hạn `det DF = f'(z)g'(w) = 0` tại z = (−1 ± i√2)/3, w = (1 ± i√2)/3. Khoảng exact `c ∈ [2,46725556; 2,46741264]` từ chặn 3,1415 < π < 3,1416, và `√c = π/2`.

## Chạy

```bash
python3 -m unittest discover -s tests   # 23 test
python3 -m benchmarks.bench            # 10 bảng, ~8 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## English summary

Small-scale study of the polynomial endomorphism F(z,w) = (z+z²+z³+(π²/4)w, w−w²+w³) from arXiv:2612.38229 (abstract only; the author's Fatou-component theorem is not reproduced). Exact rational analysis on the real line: the basins of 0 for the two coordinate maps are (−1,0] and [0,1) with parabolic rate ~1/n, but the coupling destroys all real convergence for w>0 (9,801/9,801 grid points escape, mean 3 steps). In ℂ² two balanced branches z ≈ ±i√(cw) track the origin, conjugate-symmetric, with grid basins growing as w₀→0, extreme amplitude sensitivity at w₀=0.1 (including branch switching at the exact balance point), and waiting-time phase τ flipping the destination branch — a numerical shadow of the phase-control mechanism in the abstract. Ablations: convergence persists for coupling c up to 6 and fails from 7; negative c moves the branch to the real axis; dropping the cubic terms destroys the branches at moderate scales.
