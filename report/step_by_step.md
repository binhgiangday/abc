# Milestone 1 — Cu₅₀Ni₅₀ FCC và gyroid

## 1. Kiểm tra môi trường và chuẩn bị công cụ

Mục tiêu là xây dựng mẫu nguyên tử có thể tái tạo và kiểm tra chúng bằng mô
phỏng động lực học phân tử ngắn. Checkout `/workspace/abc` ban đầu chỉ có
`README.md`. Codex Cloud chạy Python 3.12.14, có sẵn NumPy 2.3.5, SciPy
1.17.0, Matplotlib 3.10.8 và PyYAML 6.0.3. `command -v lmp` không tìm thấy
LAMMPS. Các lệnh dùng để khảo sát và cài đặt:

```sh
git status -sb
ls -la
command -v lmp
python --version
python -c 'import numpy, scipy, matplotlib, yaml; print(numpy.__version__,scipy.__version__,matplotlib.__version__,yaml.__version__)'
python -m venv --system-site-packages .venv
.venv/bin/python -m pip install lammps==2025.7.22.4.0
.venv/bin/lmp -h > /tmp/abc-lmp-help
.venv/bin/python -m pip install mpich
.venv/bin/python -m pip install -r requirements.txt
```

Lệnh trợ giúp ban đầu báo thiếu `libmpi.so.12`. Sau khi cài MPICH 5.0.2,
[smoke.py](../scripts/smoke.py) bổ sung thư mục `.venv/lib` vào đường dẫn
thư viện chỉ cho tiến trình LAMMPS. Log xác nhận phiên bản 22 Jul 2025,
Update 4 và mỗi lần chạy sử dụng một tiến trình MPI, một luồng OpenMP.
[requirements.txt](../requirements.txt) cố định phiên bản Python package
dùng trong quy trình. [AGENTS.md](../AGENTS.md) ghi quy ước tái lập và lưu kết quả.

## 2. Lấy thế tương tác EAM

EAM mô tả năng lượng nhúng phụ thuộc mật độ điện tử cục bộ cộng với năng
lượng cặp. Chọn bảng Cu–Ni nhị nguyên Onat–Durukanoğlu, phiên bản
`CuNi_v2.eam.alloy`, từ danh mục NIST. Tiêu đề file ghi thứ tự nguyên tố
`Ni Cu` và bán kính cắt 6.4527 Å. Lệnh `pair_coeff * * … Cu Ni` ánh xạ
loại nguyên tử 1 sang Cu và 2 sang Ni theo tên trong bảng.

```sh
curl -fsSL --max-time 15 https://www.ctcms.nist.gov/potentials/system/Cu-Ni/ -o /tmp/abc-nist.html
curl -fsSL https://www.ctcms.nist.gov/potentials/Download/2013--Onat-B-Durukanoglu-S--Cu-Ni/2/CuNi_v2.eam.alloy -o potentials/CuNi_v2.eam.alloy
sha256sum potentials/CuNi_v2.eam.alloy
head -5 potentials/CuNi_v2.eam.alloy
bash scripts/fetch_potential.sh
```

[fetch_potential.sh](../scripts/fetch_potential.sh) tải HTTPS vào file tạm,
kiểm tra SHA-256 rồi lưu vào `potentials/`. Kết quả kiểm tra là `OK`.
SHA-256 được ghi từ bản tải NIST để lần chạy sau có thể xác nhận nội dung
trùng khớp. Đây là checksum của dự án ghi lại sau khi tải.
[Nguồn NIST](https://www.ctcms.nist.gov/potentials/entry/2013--Onat-B-Durukanoglu-S--Cu-Ni/2013--Onat-B--Cu-Ni--LAMMPS--ipr2.html)

## 3. Tạo FCC ngẫu nhiên và cắt gyroid

[config.yaml](../config.yaml) đặt hằng số mạng ban đầu \(a=3.57\) Å.
Mỗi ô lập phương FCC có bốn vị trí phân số
`(0,0,0), (0,½,½), (½,0,½), (½,½,0)`.
[generate.py](../scripts/generate.py) lặp 12 ô theo mỗi trục, cho hộp tuần
hoàn cạnh \(L=12a=42.84\) Å và \(4\times12^3=6912\) vị trí.

Dùng một chu kỳ gyroid theo mỗi trục. Đổi tọa độ sang góc với
\(u=2\pi x/L,\ v=2\pi y/L,\ w=2\pi z/L\), rồi tính
\(G=\sin u\cos v+\sin v\cos w+\sin w\cos u\).
Bề mặt giữa ứng với \(G=0\). Chọn \(N=\mathrm{round}(\rho_r N_{bulk})\)
vị trí có \(|G|\) nhỏ nhất để tạo lớp vật liệu quanh bề mặt. Mẫu bulk giữ
mọi vị trí. Khi các giá trị làm tròn đến 12 chữ số bằng nhau, giữ thứ
tự lưới ban đầu. Mỗi mẫu dùng hoán vị ngẫu nhiên để gán chính xác một nửa
số vị trí cho Ni, phần còn lại cho Cu. Bộ sinh NumPy có seed 2026.

```sh
MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/generate.py
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/generate.py
```

Lệnh đầu sinh đủ dữ liệu nhưng Fontconfig cảnh báo về cache chỉ đọc. Lệnh
thứ hai chuyển cache sang thư mục ghi được. Các ngưỡng \(\max|G|\) thực đo
là 1.215926 và 0.312422 cho hai mẫu gyroid. Việc rời rạc hóa trên lưới FCC
và cách xử lý điểm đồng hạng có thể làm thay đổi đối xứng cục bộ ở bề mặt.

## 4. Xác minh mô hình và vẽ hình

Cùng lệnh ở bước 3 ghi và đọc lại các file `models/*.data` kiểu `atomic`,
kiểm tra số hàng, ID, loại nguyên tử và miền tọa độ. Với điều kiện biên tuần
hoàn, đồ thị nối cặp cách nhau tối đa \(1.05a/\sqrt{2}\approx2.651\) Å
để đo liên thông theo lớp láng giềng FCC thứ nhất. Mật độ tương đối bằng
\(N/N_{bulk}\); mật độ khối lượng dùng tổng khối lượng chia cho toàn bộ
thể tích hộp, gồm lỗ rỗng.

| Mẫu | Số nguyên tử | Cu | Ni | Mật độ tương đối | g/cm³ | Thành phần liên thông |
|---|---:|---:|---:|---:|---:|---:|
| Bulk | 6912 | 3456 | 3456 | 1.000000 | 8.92248 | 1 |
| Gyroid 80% | 5530 | 2765 | 2765 | 0.800058 | 7.13850 | 1 |
| Gyroid 20% | 1382 | 691 | 691 | 0.199942 | 1.78398 | 1 |

Khoảng cách cặp gần nhất là 2.524371 Å ở cả ba mẫu. Giá trị mật độ lệch
nhẹ khỏi mục tiêu vì số vị trí phải là số nguyên. Liên thông theo tiêu
chí hình học chưa chứng minh mẫu ổn định sau khi thư giãn. Hình vẽ đánh
dấu Cu bằng màu cam và Ni bằng xanh. Xem số liệu đầy đủ trong
[models.json](../results/models.json).

![Ba mô hình nguyên tử Cu–Ni](../results/models.png)

## 5. Chạy thử LAMMPS

```sh
.venv/bin/python scripts/smoke.py
```

[smoke.py](../scripts/smoke.py) đọc cấu hình và gọi `lmp` một lần cho mỗi
mẫu. [in.smoke](../scripts/in.smoke) nạp dữ liệu và EAM, tạo vận tốc Gaussian
ở 300 K, rồi tích phân NVE bằng Verlet trong 10 bước, mỗi bước 0.001 ps.
Tổng thời gian vật lý là 0.010 ps. Log ghi trạng thái ở bước 0, 5 và 10.

| Mẫu | Nguyên tử ở bước 10 | Nhiệt độ cuối (K) | Tổng năng lượng đầu (eV) | Tổng năng lượng cuối (eV) | Loop time (s) |
|---|---:|---:|---:|---:|---:|
| Bulk | 6912 | 263.3642 | −27123.634 | −27123.620 | 0.108971 |
| Gyroid 80% | 5530 | 267.66425 | −20511.255 | −20511.245 | 0.099054 |
| Gyroid 20% | 1382 | 279.6901 | −3428.9172 | −3428.9161 | 0.009135 |

LAMMPS đọc đủ nguyên tử, đi tới bước 10 cho cả ba mẫu và báo 0 lần dựng
danh sách láng giềng nguy hiểm. Nhiệt độ thay đổi vì động năng và thế năng
trao đổi trong NVE khi mạng ban đầu còn chưa thư giãn. Chênh lệch tổng
năng lượng trên bảng dùng độ chính xác in của log. Các log gốc được lưu
cho [bulk](../results/bulk.log), [80%](../results/gyroid_80.log) và
[20%](../results/gyroid_20.log).

Milestone này dùng một hiện thực ngẫu nhiên mỗi mẫu và kích thước hộp
nhỏ. Lịch nghiên cứu tiếp theo lưu trong cấu hình gồm tối đa 500 vòng
cực tiểu hóa, 1000 bước NVT, 2000 bước NPT, rồi kéo 5000 bước ở
0.05 ps⁻¹. Theo quan hệ \(\dot\epsilon\,N_{steps}\,\Delta t\), lịch kéo
đạt biến dạng 0.25. Các giai đoạn đó chưa chạy trong milestone này.
Chưa có đường ứng suất–biến dạng hay số liệu cơ tính để so sánh với HEA.
