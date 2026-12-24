# mrgrid-lab

Census exact cho **mã lưới maximally recoverable (MR)**
`T_{m×n}(1,1,1)` ở quy mô nhỏ: đặc trưng xóa theo số cyclomatic,
kích thước trường tối thiểu cho parity toàn cục rank-one và tổng
quát, và bức tranh đặc số ở cỡ tiny — nơi đặc số nhỏ đôi khi thắng,
ngược chiều khoảng cách tiệm cận.

Cảm hứng từ abstract của James Kurz, *An Unbounded Characteristic
Gap for Maximally Recoverable Grid Codes* (arXiv:2612.39280, nộp
23/12/2026, https://arxiv.org/abs/2612.39280). Chỉ đọc abstract:
lab **không** tái lập chứng minh của tác giả. Khẳng định của tác
giả (chưa tái lập ở đây): với `m >= 4` cố định,
`q(m,n,1,1,1) = n^{1+o(1)}` trên trường nguyên tố tăng trưởng,
nhưng tách đa thức không bị chặn khỏi mọi đặc số cố định khi `m`
tăng; riêng `m = 4`, đặc số 2 có cận dưới `Omega(n^{1.2326...})`.

Mô hình lab tự định nghĩa tường minh trong `mrgridlab/core.py`:
mảng `m×n` trên `F_q`, mỗi hàng tổng bằng 0, mỗi cột tổng bằng 0,
và một parity toàn cục `sum g[i][j] X[i][j] = 0`. Mẫu xóa `E` khôi
phục được iff không có codeword khác 0 hỗ trợ trong `E`; hạt nhân
của parity hàng/cột có chiều bằng số cyclomatic của đồ thị hai
phía hàng–cột của `E`, nên cyclomatic `>= 2` là không khôi phục
được với **mọi** `g`, còn cyclomatic đúng 1 khôi phục được iff
tổng luân phiên dấu của `g` quanh chu trình duy nhất khác 0. Vậy
`g` là MR (theo nghĩa của lab) iff tổng luân phiên dấu quanh mọi
chu trình đơn của `K_{m,n}` đều khác 0. Parity rank-one là
`g[i][j] = x[i] y[j]`. Trường `GF(p^s)` tự cài từ đầu, tìm kiếm
vét cạn có phá đối xứng affine/hoán vị/dịch hàng-cột, oracle xóa
bằng khử Gauss exact độc lập. Thư viện chuẩn thuần, ngẫu nhiên có
seed cố định.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 20 test, ~11 giây
python3 -m benchmarks.bench                # 10 bảng census, ~40 giây
```

## Phát hiện (census exact, phạm vi ghi rõ)

- **Đặc trưng cyclomatic khớp census trọn `3×3` trên `GF(7)`**:
  512 mẫu xóa chia thành 328 mẫu cyclomatic 0 (khôi phục hết kể cả
  không có parity toàn cục), 132 mẫu cyclomatic 1 (khôi phục hết
  khi có parity toàn cục MR, **0/132** khi không có), và 52 mẫu
  cyclomatic `>= 2` (không khôi phục được với bất kỳ `g` nào —
  hai hình chữ nhật rời nhau đã là vật cản). Parity toàn cục duy
  nhất mua đúng một chiều hạt nhân, không hơn.
- **Chặn dưới `q >= max(m,n)` rất lỏng ở cỡ tiny**: chu trình chữ
  nhật ép các hiệu hàng phân biệt nên `q >= max(m,n)`, nhưng
  rank-one `m = 3` cần `q` tối thiểu 7, 9, 13, 16, 25, 25 cho
  `n = 3..8`; `m = 4, n = 4` cần `q = 16` và `n = 5` cần `q = 25`
  (trong các `q` đã quét, nguyên tố đầu tiên chạy được là 37).
  Tỉ lệ `q/n` ở đây là 2–5 lần, xa hằng số tiệm cận `n^{1+o(1)}`
  — số chu trình ràng buộc (204 ở `4×4`, 660 ở `4×5`, 1650 ở
  `4×6`) chi phối quy mô nhỏ.
- **Tồn tại không đơn điệu theo `q`**: rank-one `m = 3, n = 3`
  chạy ở `q = 7` nhưng hỏng ở `q = 8`; `n = 6` chạy ở `q = 16`
  nhưng hỏng ở `q = 17`; `n = 7, 8` chạy ở `q = 25..31` nhưng
  hỏng ở `q = 32`. `m = 4, n = 4` rank-one chạy ở `q = 16`, hỏng
  ở 17 và 19, chạy lại ở 23 và 25, hỏng ở 27. Kích thước trường
  lớn hơn không bảo đảm gì khi đặc số đổi.
- **Đặc số nhỏ thắng ở cỡ tiny, ngược chiều tiệm cận**: `m = 4,
  n = 4` có nghiệm rank-one ở `q = 16` (đặc số 2) trong khi
  nguyên tố nhỏ nhất là 23; `m = 3, n = 4` có nghiệm ở `q = 9`
  (đặc số 3) so với nguyên tố 11; `n` lớn nhất cho rank-one
  `m = 3` là 6 ở `q = 16` nhưng chỉ 5 ở `q = 17`, và 9 ở
  `q = 27` so với 8 ở `q = 29`; `m = 4` đạt `n = 5` ở `q = 25`
  nhưng chỉ `n = 3` ở `q = 27`. Ngược lại `q = 8` sụp đổ
  (`m = 3` chỉ `n = 2`). Đây là hiệu ứng hằng số nhỏ, không mâu
  thuẫn định lý tiệm cận khi `n` lớn và đặc số cố định.
- **`g` tổng quát lấp lỗ và vượt rank-one**: với `m = 3`,
  `n = 3, 4, 5` và các ca `n = 6` đã quét, tồn tại tổng quát
  trùng rank-one (kể cả lỗ `q = 17` ở `n = 6`); nhưng `m = 4,
  n = 4` tổng quát chạy ở cả `q = 17, 19` nơi rank-one hỏng, và
  `m = 3, n = 7` tổng quát chạy ở `q = 23` và `q = 32` nơi
  rank-one hỏng. Rank-one là cấu trúc chứng minh tiện lợi, không
  phải tối ưu ở quy mô nhỏ.
- **`m = 3, x = (0,1,2)` là bài toán tập không cấp số cộng**: điều
  kiện chu trình trên `y` tương đương `y` không chứa cấp số cộng
  3 số hạng. `n` lớn nhất dạng AP-free là 3, 4, 4, 5, 6, 6, 8 tại
  `p = 7, 11, 13, 17, 19, 23, 29`; chọn `x` khác đôi khi thắng
  (`p = 13`: AP-free 4 nhưng `x = (0,1,4)` đạt `n = 5`), còn lại
  trong bảng thì bằng nhau.
- **Họ cấu trúc đơn giản hỏng có hệ thống**: `g` cộng tính
  `x[i] + y[j]` hỏng **toàn bộ** 1650 chu trình ở `4×6` (tổng
  luân phiên luôn triệt tiêu). Rank-one liên tiếp
  `x = y = 0,1,2,...` qua được mọi chữ nhật nhưng hỏng 36 chu
  trình `k = 3` và 40 chu trình `k = 4` ở cả `q = 23` lẫn
  `q = 31` — các tổng chu trình nguyên bằng 0 trên `Z` tồn tại
  dai dẳng ở mọi nguyên tố lớn; `y` bình phương giảm hỏng `k = 3`
  xuống 12 tại `q = 31` nhưng vẫn hỏng 36 chu trình `k = 4`.
- **Ngẫu nhiên gần như không bao giờ MR**: `g` ngẫu nhiên đều
  thành công 483/2000 (`3×3, q = 13`), 79/2000 (`3×4, q = 17`),
  1/2000 (`4×4, q = 31`), 36/2000 (`4×4, q = 61`) — cùng bậc
  heuristic `exp(-số chu trình/q)` nhưng thấp hơn khoảng một nửa.
  Rank-one ngẫu nhiên còn hiếm hơn nhiều: 1/2000 ở `4×5, q = 61`
  dù nghiệm cấu trúc tồn tại từ `q = 25`, và 0/1000 ở `4×6,
  q = 127`. Nghiệm MR là cấu trúc, không phải ngẫu nhiên.
- **Greedy và parity toàn cục thứ hai**: greedy chọn `y` theo thứ
  tự tự nhiên hụt tối ưu ở `m = 3, q = 19` (5 so với 6) nhưng đạt
  tối ưu ở `m = 4, q = 25` và `q = 16`. Thêm parity toàn cục thứ
  hai ngẫu nhiên cứu 2336/2523 mẫu cyclomatic 2 trong mẫu
  `|E| = 9` ở `4×4` trên `GF(16)`, nhưng cyclomatic `>= 3` vẫn
  0 — mỗi parity toàn cục mua đúng một chiều, khớp đặc trưng.

## Giới hạn

Chỉ đọc abstract; mô hình parity hàng/cột tổng bằng 0 và định
nghĩa MR theo cyclomatic là của lab, chưa đối chiếu định nghĩa
gốc trong toàn văn. Tìm kiếm tổng quát chỉ ở các ca đã liệt kê
trong benchmark; `m = 4, n = 6` và `m = 5` chưa có census tồn tại
đầy đủ. Số liệu cỡ tiny không nói gì về hằng số hay số mũ tiệm
cận của tác giả.

## English summary

Exact small-scale census for MR grid codes `T_{m×n}(1,1,1)` under
an explicitly self-defined model: row/column sums zero plus one
global parity with coefficients `g`. Erasure patterns are
recoverable iff their bipartite cyclomatic number is at most 1 and
the alternating sum of `g` around every cycle of `K_{m,n}` is
non-zero. Exhaustive searches over `GF(p^s)` (implemented from
scratch) give minimum field sizes for rank-one and general `g`:
existence is non-monotone in `q`, small characteristic often wins
at tiny sizes (e.g. rank-one `4×4` works at `q = 16` but needs
prime 23), general `g` fills rank-one holes, the `m = 3` rank-one
case with `x = (0,1,2)` is exactly AP-free sets, and random `g`
almost never works. Inspired by arXiv:2612.39280 (abstract only;
the author's asymptotic characteristic gap is not reproduced).

## Giấy phép

MIT — xem `LICENSE`.
