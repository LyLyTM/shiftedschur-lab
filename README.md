# shiftedschur-lab

Census exact cho **phương trình Schur dịch** `x + y + c = z`: số Rado
thường, số Rado off-diagonal (mỗi màu một độ dịch), và hệ hai phương
trình dùng chung biến/tổng.

Cảm hứng từ abstract của Yash Bakshi, L. Sunil Chandran, Saraswati
Girish Nanoti, *Shifted Schur equations: Off-diagonal Rado numbers and
systems with a shared variable* (arXiv:2612.38934, nộp 23/12/2026,
https://arxiv.org/abs/2612.38934). Chỉ đọc abstract: lab **không** tái
lập chứng minh của tác giả. Khẳng định của tác giả (chưa tái lập ở
đây): với `r >= 3` màu, mỗi màu `i` gán phương trình `x + y + c_i = z`,
số Rado off-diagonal hữu hạn khi và chỉ khi mọi `c_i` bằng nhau; với
hai phương trình dùng chung tổng hoặc một biến chung và độ dịch
`-1 <= c <= k`, cả hai số Rado bằng `4k + 5` khi hai độ dịch cùng
chẵn lẻ và vô hạn khi khác chẵn lẻ.

Mô hình lab tự định nghĩa tường minh trong `shiftedschurlab/core.py`:
miền `[1..N]`, biến `x, y, z` không nhất thiết phân biệt (trừ biến thể
ghi rõ); off-diagonal là cấm `x, y, z` cùng màu `i` thỏa
`x + y + c_i = z`. Abstract không in hệ phương trình, nên lab định
nghĩa hai hệ 2 màu, mọi biến đơn sắc: `sharez`
(`x + y + c = z`, `a + b + k = z`, chung tổng `z`) và `sharex`
(`x + y + c = z`, `x + a + k = b`, chung biến `x`); thêm hệ đối chứng
`sum` (`x + y + c = z1`, `x + y + k = z2`, chung cặp `x, y`). Tìm
kiếm backtracking MRV đối chiếu đếm vét cạn, tỉ lệ là `Fraction`,
thư viện chuẩn thuần.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 19 test, ~8 giây
python3 -m benchmarks.bench                # 10 bảng census, ~81 giây
```

## Phát hiện (census exact, phạm vi ghi rõ)

- **Số Rado thường tuyến tính theo độ dịch khi `c >= 0`**: `r = 1`:
  `c + 2` (`c = 0..4`); `r = 2`: `4c + 5` (5, 9, 13, 17, 21);
  `r = 3`: `13c + 14` (14, 27, 40, 53 tại `c = 0..3`). Hệ số
  1, 4, 13 đúng `(3^r - 1)/2` ở ba giá trị `r` đã kiểm — lab không
  khẳng định công thức cho `r >= 4` (chưa kiểm chứng được ở quy mô đó).
- **Độ dịch âm sụp đổ**: `c = -1` có số Rado 1 ở mọi `r` (vì
  `1 + 1 - 1 = 1`); `r = 3` cho đúng `-c` ở `c = -8..-1`
  (8, 7, 6, 5, 4, 3, 2, 1), còn `r = 2` là 7, 6, 5, 5, 4, 3, 2, 1 —
  lệch một đơn vị từ `c <= -6`.
- **Tô màu cực trị 2 màu duy nhất sai khác hoán vị màu**: tại
  `N = Rado - 1` đúng 2 tô màu tránh nghiệm cho `c = 0..3`, dạng khối
  đối xứng (ví dụ `c = 2`: `000111111000`). Ba màu phong phú hơn:
  18 (`c = 0`), 24 (`c = 1`), 48 (`c = 2`) tô màu cực trị.
- **Số tô màu tránh nghiệm không đơn điệu theo `N`**: `r = 3, c = 0`
  tăng 3, 6, 18, 30, 66, 120, 258, 288 tới đỉnh 546 tại `N = 9` rồi
  tụt 300, 186, 114, 18 và 0 tại `N = 14` — phần lớn tô màu tránh
  nghiệm sống ở giữa khoảng, không sát ngưỡng.
- **Off-diagonal: độ dịch không bằng nhau thì tránh được mãi bằng tô
  màu tuần hoàn**: mọi bộ ba đã thử đều có phép gán lớp dư modulo `m`
  nhỏ (`(0,0,1)`, `(0,1,2)`, `(0,3,6)`, `(0,9,18)` với `m = 2`;
  `(0,2,4)`, `(2,4,6)`, `(-3,5,5)` với `m = 3`; `(0,6,12)` cần
  `m = 4`), mỗi trường hợp đúng 2 phép gán ở modulo tối thiểu, và tô
  màu tuần hoàn tương ứng kiểm chứng tránh nghiệm tới `N = 400`.
  Đếm exact: tại `N = 15`, `(0,0,0)` còn 0 tô màu tránh nghiệm trong
  khi `(0,0,1)` còn 3.756 và `(0,2,4)` còn 16.264. Lưu ý điều kiện
  modular phải xét mọi `a + b + c_i` trong lớp màu (hợp của nhiều lớp
  dư); điều kiện chéo `a + c_i != 0` là không đủ — bản đầu của lab
  sai đúng điểm này và test đã bắt được.
- **Hai hệ `sharez`/`sharex` khớp đúng `4k + 5` của abstract**: mọi
  `-1 <= c <= k <= 3` cùng chẵn lẻ cho ngưỡng đúng `4k + 5` ở cả hai
  hệ; khác chẵn lẻ thì tô màu theo chẵn lẻ tránh nghiệm ở mọi `N`
  (kiểm chứng `N = 200`; lý do: nghiệm đơn sắc trong lớp chẵn lẻ `p`
  ép độ dịch `= p mod 2`, hai độ dịch khác chẵn lẻ không thể cùng
  thỏa). Nhưng định nghĩa hệ rất nhạy: hệ đối chứng `sum` (chung cặp
  `x, y`) **không** có ngưỡng `4k + 5` — tô màu tuần hoàn `0011`
  tránh nghiệm `c = -1, k = 1` tới `N = 200`, xa quá 9.
- **Biến thể yếu/phân biệt đắt hơn hẳn**: cấm `x = y` (weak) nâng
  ngưỡng `r = 2, c = 0` từ 5 lên 9 và `r = 3, c = 0` từ 14 lên 24;
  bắt `x, y, z` đôi một phân biệt cứu cả trường hợp suy biến
  `c = -1` (ngưỡng 10 ở `r = 2`, 25 ở `r = 3`, so với 1 ở bản thường).
- **Greedy thua xa tối ưu ở 3 màu**: tô lần lượt màu nhỏ nhất khả thi
  chỉ tới `N = 7/17/27` so với tối đa 13/26/39 (`c = 0/1/2`, tỉ lệ
  khoảng 9/13), trong khi 2 màu greedy gần chạm (3/4, 7/8, 11/12).
- **Nghiệm đơn sắc tối thiểu tăng chậm sau ngưỡng**: census mọi tô
  màu 2 màu `c = 0`: min số nghiệm (triple `x <= y`) là 1 tại
  `N = 5` (16 tô màu đạt), 2 tại `N = 8` (chỉ 4 tô màu), 4 tại
  `N = 10` (22 tô màu); trung bình exact tại `N = 5` là 2 — triple
  lặp `(x, x, z)` đóng góp gấp đôi triple phân biệt (xác suất đơn
  sắc 1/2 so với 1/4).

Giới hạn: chỉ đọc abstract nên định nghĩa hệ của lab là diễn giải
tường minh (khớp số `4k + 5` nhưng không khẳng định trùng định nghĩa
gốc); census `r >= 4` và `c` lớn ngoài tầm backtracking hiện tại;
tính vô hạn off-diagonal mới kiểm chứng bằng xây dựng tuần hoàn cho
các bộ độ dịch đã liệt kê, không phải chứng minh cho mọi bộ.

## English summary

Exact census lab for shifted Schur equations `x + y + c = z`, inspired
by the abstract of arXiv:2612.38934 (abstract only; the authors'
proofs are not reproduced). Findings: ordinary Rado numbers are
linear in the shift for `c >= 0` (`c+2`, `4c+5`, `13c+14` for
`r = 1, 2, 3`); negative shifts collapse (`c = -1` forces at `N = 1`);
2-color extremal colorings are unique up to swapping colors while
3-color counts are 18/24/48; avoid-coloring counts are non-monotone
in `N` (peak 546 at `N = 9`, zero at `N = 14` for `r = 3, c = 0`);
unequal off-diagonal shifts admit small-modulus periodic avoiding
colorings (verified to `N = 400`), with exactly 2 assignments at the
minimal modulus in every tested case; the lab's two explicitly
defined shared-sum/shared-variable systems both reproduce the
abstract's `4k + 5` threshold with a parity obstruction otherwise,
while a shared-pair variant does not; weak/distinct variants raise
thresholds sharply; greedy coloring reaches only about 9/13 of the
3-color optimum. Standard library only, exact integer/Fraction
arithmetic.
