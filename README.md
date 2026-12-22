# atspexact-lab — ATSP chính xác: kỳ vọng đa thức vs họ hiếm khó (thu nhỏ)

Mô phỏng thu nhỏ cơ chế trong abstract **Exact Asymmetric TSP in
Polynomial Expected Time** (arXiv:2612.33861, nộp 21/12/2026): một
thuật toán xác định chính xác cho ATSP chạy trong thời gian kỳ vọng đa
thức khi chi phí cung độc lập đều [0,1]; tìm kiếm cố định từng cung
trước khi chuyển sang liệt kê, và đếm ngược đường tìm kiếm để xử lý
các kiểm định phụ thuộc nhau; thuật toán "nhanh với xác suất cao"
trước đó có kỳ vọng công việc hàm mũ trên cùng phân phối — tuyên bố
của tác giả, chưa tự tái lập ở quy mô thật.

Repo này chỉ đọc abstract nên **tái dựng tường minh** cơ chế ở quy mô
đồ chơi: assignment relaxation (DP tập con chính xác), branch-and-bound
loại subtour kiểu Bellmore–Malone, rẽ nhánh cố định/cấm một cung, cố
định cung theo kiểm định chặn dưới (reduced-cost fixing) toàn bộ vs
chọn lọc, liệt kê đường đi có cắt tỉa, Held-Karp, và kỳ vọng số nút
**chính xác bằng Fraction** trên toàn bộ vũ trụ ma trận chi phí rời
rạc nhỏ. Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests   # 13 test
python3 -m benchmarks.bench             # 8 bảng, ~66 giây
```

## Phát hiện chính (mô hình đồ chơi)

- **Chi phí đều [0,1]: số nút B&B tăng chậm, gap assignment ~6%
  không đổi theo n.** E[nút] = 2,56 → 4,20 → 5,74 → 8,50 → 13,88 khi
  n = 6 → 8 → 9 → 10 → 12 (50 mẫu/n), trung vị 1 → 8, trong khi
  P(assignment gốc đã là tour) tụt 0,60 → 0,18. Chặn dưới assignment
  luôn hụt tour tối ưu khoảng 5–6% — công việc của B&B là chứng minh
  tối ưu chứ không phải tìm tour: heuristic greedy+relocate/swap đã
  tối ưu sẵn ở 300/400 instance n=10.
- **Kỳ vọng chính xác trên vũ trụ rời rạc**: n=3 mọi assignment đều là
  3-cycle nên E[nút] = 1 đúng, gap = 0. n=4, K=2 (4.096 ma trận):
  E[nút] = 1,1714 (rẽ nhánh subtour) vs 1,3428 (cố định/cấm cung),
  P(assignment là tour) = 0,6338, E[gap] = 0,0864. Rẽ nhánh cấm từng
  cung của subtour (nhánh chồng nhau) thắng phân hoạch cố định/cấm
  một cung ở cả kỳ vọng chính xác lẫn Monte Carlo (đều n=9: 5,0 vs
  7,9 nút; 2-cycle n=10: 59,9 vs 116,6).
- **Họ hiếm khó nhân đôi số nút mỗi +2 thành phố**: trồng các 2-cycle
  chi phí ~0, mọi cung khác đều [0,5;1] — assignment tối ưu là hợp
  các 2-cycle, gap tuyệt đối 1,81 → 3,39. E[nút] = 14,3 → 30,1 →
  60,8 → 115,2 khi n = 6 → 8 → 10 → 12, tức ~2^(n/2), trong khi
  instance đều cùng n chỉ 11,2 nút ở n=12. Đây là cơ chế đứng sau
  cảnh báo của abstract: một họ instance hiếm có công việc hàm mũ sẽ
  nuốt kỳ vọng dù thuật toán nhanh với xác suất cao.
- **Hỗn hợp hiếm khó định lượng hoá**: trộn họ 2-cycle với xác suất
  eps vào instance đều n=12, E[nút] = 11,17 (eps=0) → 12,31
  (eps=1%, họ khó chiếm 10,2% tổng việc) → 22,61 (eps=10%, họ khó
  chiếm 55,6%). Chỉ cần eps ~ 1/E[nút|khó] là kỳ vọng đã bị họ hiếm
  chi phối — "nhanh với xác suất cao" và "nhanh trong kỳ vọng" là hai
  tuyên bố khác hẳn nhau.
- **Hoà chi phí (ties) giúp cắt tỉa, không hại**: chi phí rời rạc
  {0..K-1} n=9, E[nút] = 1,00 (K=2, max cũng 1: chặn dưới chạm
  incumbent ngay ở gốc nhờ hoà) → 3,00 (K=4) → 4,85 (K=16) → 6,12
  (K=256, gần liên tục), dù P(assignment là tour) ở K=2 chỉ 0,183 —
  thấp nhất. Chứng minh tối ưu rẻ đi khi nhiều nghiệm cùng giá.
- **Cố định cung chọn lọc thắng áp đảo cố định mọi cung**: kiểm định
  chặn dưới cho mọi cung tốn 259,8 kiểm định (n=9) / 308,7 (n=10) để
  giảm nút 7,23 → 6,10 / 6,63 → 4,80; chỉ kiểm định cung nằm trong
  subtour của assignment hiện tại đạt **đúng cùng mức giảm nút** với
  9,1 / 14,4 kiểm định — ít hơn ~28 lần / ~21 lần. Tổng việc
  (kiểm định + nút) 15,2 vs 265,9. Đây là phiên bản đồ chơi của ý
  "cố định từng cung" trong abstract: kiểm định phụ thuộc nhau phải
  chọn lọc, quét toàn bộ thì chi phí kiểm định nuốt hết lợi ích.
- **Liệt kê và Held-Karp thua xa B&B về số nút**: đều n=9, liệt kê
  đường đi có cắt tỉa 326,1 nút, Held-Karp 3.592 trạng thái, so B&B
  5,0 nút; 2-cycle n=10: 4.402,4 / 9.225 so 59,9. Nhưng mỗi nút B&B
  là một lần giải assignment O(n·2^n) trong bản đồ chơi này, nên số
  nút không phải thời gian — ở quy mô thật assignment phải giải bằng
  Hungarian O(n^3).
- **Đuôi phân phối n=10 đều (400 mẫu)**: E[nút] = 7,63, trung vị 5,
  p95 = 26, max 81, P(nút=1) = 0,312, P(nút>20) = 0,065, top 1%
  instance chiếm 8,5% tổng số nút — đuôi nặng vừa, chưa phải đuôi
  nuốt kỳ vọng ở quy mô này.

## Bắt/sửa trong lúc dựng

- Tiêu chí cố định cung `chặn >= ub` loại mất mọi tour tối ưu khi
  incumbent đã tối ưu; phải dùng `> ub` chặt (kèm epsilon 1e-9 cho
  float: chặn dưới cộng theo thứ tự hàng lệch incumbent cộng theo
  thứ tự tour tới 4e-16 và từng gây cố định sai cả một assignment
  toàn subtour).
- Kiểm định cố định cung phụ thuộc nhau thật: dùng assignment cũ sau
  khi đã cố định/cấm một cung trong cùng vòng quét tạo tập cung bắt
  buộc mâu thuẫn; phải quét lại từ đầu sau mỗi thay đổi — đúng điểm
  abstract nhấn mạnh về kiểm định phụ thuộc.
- Incumbent heuristic không tôn trọng cung bắt buộc/cấm của nút gốc
  khiến B&B trả tour vi phạm ràng buộc; phải kiểm tra và bỏ incumbent
  khi không khớp.

## Giới hạn

Chỉ đọc abstract, chưa đọc toàn văn: thuật toán thật (cố định cung
theo thứ tự nào, đếm ngược đường tìm kiếm ra sao, ngưỡng chuyển sang
liệt kê) chưa được đối chiếu; đây là tái dựng cơ chế, không phải tái
lập chứng minh. Assignment giải bằng DP tập con O(n·2^n) nên n ≤ 12;
số nút là thước đo công việc tương đối, không phải thời gian chạy.
Họ 2-cycle trồng là họ khó tự dựng, không khẳng định nó là họ làm
thuật toán trong abstract chậm.

## English summary

Toy reconstruction of the mechanism in arXiv:2612.33861 (abstract
only): exact ATSP via assignment relaxation + subtour-elimination
branch-and-bound, arc fixing by bound tests, enumeration, Held-Karp,
and exact Fraction expectations over all small discrete cost matrices.
Uniform [0,1] costs need few B&B nodes (mean 13.9 at n=12, assignment
gap ~6%); a planted 2-cycle family doubles nodes every +2 cities
(~2^(n/2)), and mixing it in with probability eps shows how a rare
hard family dominates expected work. Selective arc fixing (subtour
arcs only) matches full arc fixing's node reduction with ~28x fewer
bound tests. Pure standard library; 13 tests, 8 benchmark tables.
