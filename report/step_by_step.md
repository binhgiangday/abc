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

# Milestone 2 — Mô phỏng kéo và cơ tính

## 1. Dùng lại dữ liệu và chạy theo thứ tự bulk → gyroid 80% → gyroid 20%

Dùng lại ba file `models/*.data` và bảng EAM đã xác minh ở Milestone 1.
Không tải lại thế hoặc tạo lại mẫu. Điều kiện biên tuần hoàn theo cả ba
trục. LAMMPS 22 Jul 2025 Update 4 chạy mỗi mẫu một lần, một rank MPI và
một luồng OpenMP. Python đọc [config.yaml](../config.yaml), kiểm tra SHA-256
của thế và đối chiếu số nguyên tử với bảng Milestone 1 trước khi gọi LAMMPS.

```sh
cd /workspace/abc
sha256sum potentials/CuNi_v2.eam.alloy
.venv/bin/python scripts/run_simulations.py
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_mechanics.py
```

[run_simulations.py](../scripts/run_simulations.py) truyền đường dẫn, seed,
nhiệt độ, số bước và tốc độ biến dạng bằng các đối số `-var` tới
[lammps/in.tensile](../lammps/in.tensile). Log gốc nằm trong
[results/logs](../results/logs). Kết quả đã có được giữ lại khi gọi lại
runner. Phân tích đọc log và quỹ đạo, vì vậy có thể chạy lại phân tích mà
không cần chạy lại mô phỏng.

## 2. Cực tiểu hóa và cân bằng nhiệt–áp

Tối ưu tọa độ ở thể tích cố định để giảm lực dư do hợp kim ngẫu nhiên và
bề mặt lỗ. `min_style cg` dùng gradient liên hợp. Giới hạn 500 vòng và
tối đa 5000 lần đánh giá năng lượng. Hai ngưỡng dừng lần lượt là thay
đổi năng lượng tương đối và chuẩn lực. Sau đó tạo vận tốc Gaussian
với seed 2026 và loại động lượng khối tâm. NVT điều khiển nhiệt độ
300 K trong 1000 bước ở thể tích cố định. NPT đẳng hướng chạy 2000 bước
ở 300 K và 0 bar để hộp co giãn đồng đều. Bước thời gian là 0.001 ps.
Thời gian giảm chấn nhiệt và áp lần lượt là 0.1 ps và 1 ps.

```lammps
min_style cg
minimize 1.0e-10 1.0e-6 ${min_iterations} $(10*v_min_iterations)
velocity all create ${temperature} ${seed} mom yes rot no dist gaussian
fix equilibrate all nvt temp ${temperature} ${temperature} 0.1
run ${nvt_steps}
unfix equilibrate
fix equilibrate all npt temp ${temperature} ${temperature} 0.1 iso 0.0 0.0 1.0
run ${npt_steps}
```

Đánh giá hình học trước và sau cân bằng bằng phần nguyên tử trong cụm
liên thông lớn nhất, dùng bán kính 3 Å và khoảng cách tuần hoàn. Trên
lưới đều 32³, tính khoảng cách tới nguyên tử gần nhất. Tỷ lệ điểm xa
hơn 4 Å là chỉ báo lỗ lớn, không phải độ rỗng hình học tuyệt đối.
Cờ thay đổi lớn bật nếu hộp co hơn 25% thể tích, cụm lớn nhất chứa
dưới 99% nguyên tử, hoặc chỉ báo lỗ ban đầu trên 0.1% (ít nhất 33 điểm lưới) nhưng giảm xuống dưới một nửa giá trị đầu.
Mật độ khối lượng bằng tổng khối lượng chia cho thể tích hộp. Mật độ
tương đối là tỷ số với bulk ở cùng giai đoạn, trước hoặc sau cân bằng.

## 3. Kéo đơn trục theo z và xuất dữ liệu

Đóng băng kích thước hộp ngay sau NPT bằng biểu thức tính tức thời
`$(...)`. Ghi cả ba cạnh với dòng `REFERENCE`. Đặt lại chỉ số bước
về 0 để hình đầu tiên trong quỹ đạo chính là cấu hình đã cân bằng.

```lammps
reset_timestep 0
variable lx0 equal $(lx:%.16g)
variable ly0 equal $(ly:%.16g)
variable lz0 equal $(lz:%.16g)
fix transverse all npt temp ${temperature} ${temperature} 0.1 x 0.0 0.0 1.0 y 0.0 0.0 1.0 couple none
fix stretch all deform 1 z erate ${strain_rate} units box remap x
dump frames all custom ${dump_every} ${trajectory} id type x y z
run ${tensile_steps}
```

`erate` đặt tốc độ biến dạng kỹ thuật cố định 0.05 ps⁻¹.
`remap x` biến đổi affine tọa độ theo hộp. Bộ điều áp điều khiển
x và y độc lập với mục tiêu 0 bar và để `fix deform` điều khiển z.
Sau 5000 bước, thời gian kéo là 5 ps và biến dạng đạt 0.25.
`thermo 20` ghi trên bội số 20 và tại đầu/cuối mỗi giai đoạn.
`dump ... custom 250` ghi từ bước 0 đến 5000. Mỗi khung có ID,
nguyên tố theo mã loại, tọa độ và giới hạn hộp tuần hoàn.

Biến dạng kỹ thuật `ε = (Lz − Lz0) / Lz0`; ứng suất kéo hiệu dụng
`σ = −Pzz / 10000` (GPa), vì LAMMPS xuất áp suất theo bar trong
`units metal`. Áp suất gồm phần động học và virial trên thể tích
hộp tức thời, gồm cả lỗ. Dấu trừ đổi quy ước áp suất dương khi nén
sang ứng suất dương khi kéo. Vì dùng thể tích tức thời, đây là ứng
suất hiệu dụng kiểu Cauchy kết hợp với biến dạng kỹ thuật.

## 4. Tính cơ tính từ dữ liệu thô

[analyze_mechanics.py](../scripts/analyze_mechanics.py) đối chiếu bước thermo,
số nguyên tử, kích thước hộp gốc, lịch biến dạng và các khung quỹ đạo.
Các công thức trực tiếp trong mã:

```python
strain = (tensile[10] - ref[2]) / ref[2]
stress = -tensile[7] / 10000
slope, intercept = np.polyfit(strain[elastic], stress[elastic], 1)
```

Hồi quy có hệ số chặn trên khoảng 0–2% biến dạng để bao quát dao động ở đoạn đầu. Chấp nhận mô đun
khi độ dốc dương và R² ≥ 0.90. Đường offset song song là
`b + E(ε − 0.002)`. Tìm giao điểm từ trên xuống sau vùng fit và
không muộn hơn đỉnh UTS. Dùng trung bình trượt 5 điểm cho phép tìm
giao điểm, yêu cầu ba mẫu liên tiếp dưới hoặc bằng đường offset và
nội suy tuyến tính. Nếu không thỏa điều kiện thì ghi N/A.
UTS là ứng suất lớn nhất đo được trong các mẫu thermo thô. Tích phân
hình thang ứng suất thô từ 0.20 tới 0.25 rồi chia cho 0.05 để lấy
ứng suất chảy trung bình. Chỉ báo mềm hóa bằng
`100 × (UTS − ứng suất chảy trung bình) / UTS`, áp dụng khi UTS
dương và đỉnh nằm trước cửa sổ 0.20–0.25. Đường chuẩn Gibson–Ashby
dùng `E/E_bulk = (ρ/ρ_bulk)²` và mật độ tương đối sau cân bằng.

## 5. Kết quả cân bằng và đánh giá cấu trúc

| Mẫu | Vòng cực tiểu | Thế năng đầu → cuối (eV) | Cạnh hộp sau NPT (Å) | Nhiệt độ cuối NVT (K) | Nhiệt độ NPT trung bình 0.5 ps cuối (K) | Áp suất NPT trung bình 0.5 ps cuối (bar) |
|---|---:|---:|---:|---:|---:|---:|
| Bulk | 37 | −27391.63 → −27405.41 | 43.19408 | 313.67 | 299.30 | 11.22 |
| Gyroid 80% | 57 | −20725.66 → −20766.73 | 40.60798 | 313.22 | 324.29 | −27.27 |
| Gyroid 20% | 500 | −3482.47 → −4094.74 | 31.68133 | 411.73 | 349.11 | −3054.46 |

Bulk và gyroid 80% chạm ngưỡng dừng năng lượng; gyroid 20% chạm giới hạn
500 vòng. Hộp vẫn lập phương tại thời điểm tham chiếu. Các áp suất trong
bảng là trung bình của ba thành phần pháp tuyến. Hệ số biến thiên thể
tích trong 0.5 ps cuối NPT lần lượt là 0.0203%, 0.2514% và 5.1662%.

| Mẫu | Mật độ trước → sau (g/cm³) | Mật độ tương đối trước → sau | Thể tích sau / trước | Chỉ báo lỗ lớn trước → sau | Khoảng trống cực đại trước → sau (Å) |
|---|---:|---:|---:|---:|---:|
| Bulk | 8.92216 → 8.70454 | 1.00000 → 1.00000 | 1.02500 | 0% → 0% | 1.59 → 1.72 |
| Gyroid 80% | 7.13824 → 8.38119 | 0.80006 → 0.96285 | 0.85170 | 0.391% → 0% | 4.78 → 1.98 |
| Gyroid 20% | 1.78392 → 4.41075 | 0.19994 → 0.50672 | 0.40445 | 38.080% → 19.614% | 8.98 → 9.67 |

Cả ba mẫu giữ 100% nguyên tử trong một cụm liên thông theo bán kính đã
chọn. Bulk giữ cấu trúc đặc và thể tích gần ổn định ở cuối NPT. Gyroid 80%
co 14.83% và mất các lỗ lớn quan sát được lúc đầu. Gyroid 20% co 59.56%,
mật độ tương đối tăng lên 0.507. Một vùng rỗng lớn vẫn tồn tại, nhưng
mẫu đã đặc lại đáng kể và nhiệt độ, áp suất, thể tích vẫn biến động.
Vì vậy hai kiến trúc gyroid ban đầu không ổn định trong lịch chạy này.
Không chạy lại mẫu nào. Các tiêu chí hình học là phép kiểm tra nhanh
ở hai thời điểm, chưa xác định chi tiết topo hay cơ chế biến dạng.
Dữ liệu đầy đủ nằm trong [stability.csv](../results/csv/stability.csv).

## 6. Kết quả kéo và cách đọc hình

Ba mô phỏng đã hoàn thành 5000 bước kéo, với biến dạng cuối 0.25 và số
nguyên tử lần lượt là 6912, 5530 và 1382. Mỗi đường có 251 điểm thermo
và 21 khung quỹ đạo từ bước 0 đến 5000. Không mất nguyên tử và LAMMPS
báo 0 lần dựng danh sách láng giềng nguy hiểm. Tổng thời gian thực tế
của từng lần chạy là 2 phút 17 giây, 1 phút 49 giây và 23 giây.

| Mẫu | E (GPa) | R² đoạn đầu | Giới hạn chảy 0.2% (GPa) | UTS (GPa) | Ứng suất chảy 20–25% (GPa) | Mềm hóa |
|---|---:|---:|---:|---:|---:|---:|
| Bulk | 81.85 | 0.955 | 8.08 | 11.81 | 5.37 | 54.56% |
| Gyroid 80% | N/A | 0.820 | N/A | N/A | N/A | N/A |
| Gyroid 20% | N/A | 0.616 | N/A | N/A | N/A | N/A |

![Đường ứng suất–biến dạng của ba mẫu](../figures/stress_strain.png)

Bulk đạt đỉnh ở biến dạng 0.158 rồi giảm ứng suất rõ rệt. Hai đường nét
đứt là kết quả đo của các cấu trúc đã thay đổi trước khi kéo. Đỉnh đo
được lần lượt là 3.13 GPa tại biến dạng 0.244 và 2.37 GPa tại 0.201.
Các đỉnh này được lưu dưới cột `observed_peak_gpa`, còn các giá trị cơ
tính gán cho kiến trúc gyroid ban đầu được đánh N/A.

![Mô đun Young theo mật độ tương đối](../figures/young_modulus.png)

![Độ bền kéo cực đại theo mật độ tương đối](../figures/ultimate_strength.png)

Hai hình theo mật độ dùng giá trị sau NPT trên trục hoành. Chỉ bulk
được đưa vào phép so sánh cơ tính, nên các hình chưa thiết lập xu hướng
định lượng theo mật độ.

![So sánh chỉ số mềm hóa](../figures/strain_softening.png)

Chỉ số bulk 54.56% mô tả mức giảm từ đỉnh tới trung bình cuối cửa sổ kéo.
Các vị trí N/A đánh dấu hai mẫu gyroid bị thay đổi hình học.

![Mô đun chuẩn hóa và tham chiếu Gibson–Ashby](../figures/gibson_ashby.png)

Điểm bulk ở (1, 1) theo định nghĩa chuẩn hóa. Đường bình phương là tham
chiếu, và với dữ liệu hiện tại chưa thể kiểm chứng luật này cho gyroid.

Áp suất ngang có mục tiêu 0 bar nhưng có độ trễ do kéo nhanh và thời gian
giảm chấn 1 ps. Hai giá trị trung bình x/y lần lượt khoảng +386/−1307 bar
(bulk), −202/−231 bar (gyroid 80%) và −1799/−1968 bar (gyroid 20%).
Các số cơ tính bulk là ước lượng cho một hộp nhỏ, một seed, một hướng
kéo, lịch nhiệt ngắn và tốc độ 0.05 ps⁻¹; không dùng làm thông số vật
liệu vĩ mô. Định nghĩa vùng fit, tốc độ lấy mẫu và mức dao động ứng suất
ảnh hưởng đến mô đun, điểm offset và đỉnh lấy mẫu.

CSV cho [cơ tính](../results/csv/mechanical_properties.csv), thermo, đường
kéo và tham chiếu bình phương nằm trong [results/csv](../results/csv).
Các file [quỹ đạo nén](../results/trajectories) chứa đủ 21 khung mỗi mẫu
để phân tích tiếp, gồm cấu hình cân bằng ở bước 0. Có thể đọc bằng
`gzip -dc results/trajectories/bulk.lammpstrj.gz`.
