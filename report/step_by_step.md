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

# Milestone 2.1 — Cân bằng gyroid với hộp cố định

## 1. Tại sao thử thay đổi quy trình

Trong Milestone 2, `fix npt ... iso 0.0 0.0 1.0` cho phép ba cạnh hộp
co giãn đồng đều để điều chỉnh áp suất trung bình về 0 bar. Nguyên tử
ở bề mặt lỗ có ít láng giềng hơn trong khối đặc. Tái cấu trúc bề mặt
có thể giảm năng lượng trong khi bộ điều áp cho phép hộp co dưới
áp suất kéo. Hai hiệu ứng này phù hợp với thể tích giảm và mật độ
`m/V` tăng đã quan sát. Log không tách riêng đóng góp của từng cơ
chế, và gyroid 20% vẫn biến động mạnh khi NPT kết thúc.

NVT giữ số nguyên tử và thể tích cố định, dùng bộ điều nhiệt để kiểm
soát nhiệt độ. Áp suất là kết quả đo. NPT kiểm soát nhiệt độ và áp
suất mục tiêu, cho phép thể tích thay đổi. Ở Milestone 2.1, giữ thể
tích toàn hộp trong giai đoạn chuẩn bị loại bỏ sự tăng mật độ trung
bình do co hộp. Nguyên tử vẫn có thể dịch chuyển, làm thành lỗ dày lên,
đổi hình hoặc đóng lỗ cục bộ dù thể tích tổng không đổi.

## 2. Thực thi và các lệnh LAMMPS thay đổi

Dùng lại hai mẫu gyroid FCC Cu₅₀Ni₅₀ và thế EAM Onat–Durukanoğlu.
Runner kiểm tra SHA-256 của thế và số nguyên tử trước khi chạy. Lệnh
thực tế từ thư mục gốc:

```sh
.venv/bin/python scripts/run_simulations.py --fixed-box
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_fixed_box.py
```

[in.tensile_fixed_box](../lammps/in.tensile_fixed_box) giữ nguyên các
lệnh `units metal`, `boundary p p p`, `pair_style eam/alloy` và cực
tiểu hóa CG tối đa 500 vòng ở kích thước hộp ban đầu. Runner truyền
`fixed_box_nvt_steps: 3000` vào biến `nvt_steps` cho input mới. Khối
NPT đẳng hướng của input cũ đã được bỏ. Tạo vận tốc với seed 2026 như
trước, rồi thực hiện:

```lammps
fix equilibrate all nvt temp ${temperature} ${temperature} 0.1
run ${nvt_steps}
unfix equilibrate
reset_timestep 0
variable lz0 equal $(lz:%.16g)
fix tensile_thermostat all nvt temp ${temperature} ${temperature} 0.1
fix stretch all deform 1 z erate ${strain_rate} units box remap x
run ${tensile_steps}
```

`fix equilibrate` điều nhiệt ở 300 K trong 3000 bước (3 ps) với thời
gian giảm chấn 0.1 ps. `unfix` kết thúc bộ tích phân trước khi đổi mốc
bước và ghi ba cạnh tham chiếu, đều bằng 42.84 Å. Trong giai đoạn kéo,
`fix tensile_thermostat ... nvt` thay cho `fix transverse ... npt`
của input cũ. Nó tích phân và điều nhiệt nhưng không điều áp. Thể tích
thay đổi do `fix deform` kéo trục z. `erate` dùng tốc độ biến dạng
kỹ thuật 0.05 ps⁻¹, còn `remap x` biến đổi affine tọa độ theo hộp.
Với 5000 bước và bước thời gian 0.001 ps, biến dạng z đạt 0.25.

Giữ `Lx` và `Ly` cố định nghĩa là biến dạng ngang bằng 0, vật liệu
không tự co ngang theo hiệu ứng Poisson. Ứng suất ngang có thể phát
triển và độ dốc dọc trục là độ cứng biểu kiến dưới ràng buộc ngang.
Trong dữ liệu lưu từ Milestone 2, bulk và gyroid cũ có điều khiển
áp suất ngang với mục tiêu 0 bar và được phép đổi `Lx`, `Ly`.
Các đường kéo giữa hai giao thức khác nhau cả về cấu hình đầu lẫn
ràng buộc khi chịu tải.

## 3. Kiểm tra trước khi kéo và quy ước phân tích

Từ cấu hình bước 0, dựng đồ thị láng giềng tuần hoàn với bán kính
3 Å và báo tỷ lệ nguyên tử trong cụm lớn nhất. Trên lưới 32³, tính
khoảng cách tới nguyên tử gần nhất. Tỷ lệ điểm xa hơn 4 Å cho phép
đối chiếu trực tiếp với Milestone 2. Dùng thêm ngưỡng 2.5 Å để
nhận ra thay đổi ở lỗ nhỏ và hệ số Jaccard `|A ∩ B|/|A ∪ B|`,
trong đó A và B là tập điểm vượt ngưỡng trước và sau cân bằng trên
lưới tọa độ phân số. Đây là chỉ báo hình học phụ thuộc ngưỡng và
độ phân giải, chưa đo trực tiếp độ rỗng liên tục hoặc liên thông
của mạng lỗ. Mật độ tương đối trong bảng so sánh dùng cùng mẫu
bulk ban đầu làm mẫu số cho cả hai giao thức.

Dùng 0.5 ps cuối NVT để tính trung bình nhiệt độ, độ lệch chuẩn và
ba thành phần áp suất. Cấu hình ngay trước khi kéo còn có nhiệt độ
và áp suất tức thời ở bước 0. Áp suất âm tương ứng ứng suất kéo
dương. Không loại ứng suất dư khỏi đường cong. Biến dạng và ứng suất
vẫn tính theo `(Lz − Lz0)/Lz0` và `−Pzz/10000` (GPa), dùng toàn
thể tích hộp tức thời. Dùng lại phép fit 0–2%, điều kiện R² ≥ 0.90,
offset 0.2%, đỉnh lấy mẫu và cửa sổ chảy 20–25% của Milestone 2.
Độ dốc trong trường hợp giữ ngang là độ cứng dọc trục biểu kiến.
Cờ thay đổi hình học bật nếu cụm lớn nhất dưới 99%, Jaccard nhỏ
hơn 0.5, khoảng cách cực đại tới nguyên tử gần nhất tăng trên 50%,
hoặc tỷ lệ điểm xa hơn 4 Å giảm quá nửa với tỷ lệ ban đầu trên 0.1%. Khi đó giữ đường cong đo được và đánh N/A cho các
cơ tính gán cho kiến trúc ban đầu.

## 4. Kết quả cân bằng

| Mẫu | Cạnh hộp NPT cũ → NVT mới (Å) | Mật độ NPT cũ → NVT mới (g/cm³) | Điểm cách nguyên tử >4 Å, đầu → NPT cũ → NVT mới | Jaccard 2.5 Å, NPT cũ → NVT mới | Khoảng cách cực đại, đầu → NPT cũ → NVT mới (Å) |
|---|---:|---:|---:|---:|---:|
| Gyroid 80% | 40.608 → 42.840 | 8.381 → 7.138 | 0.391% → 0% → 0.327% | 0.000 → 0.722 | 4.78 → 1.98 → 4.74 |
| Gyroid 20% | 31.681 → 42.840 | 4.411 → 1.784 | 38.080% → 19.614% → 55.783% | 0.310 → 0.509 | 8.98 → 9.67 → 16.57 |

Mật độ tương đối trước và sau NVT giữ nguyên ở 0.80006 và 0.19994.
Nếu lấy khối lượng riêng bulk **ban đầu** làm mẫu số chung, hai giá
trị sau NPT cũ là 0.93937 và 0.49436. Milestone 2 báo 0.96285 và
0.50672 vì dùng bulk **sau NPT** làm mẫu số. Dùng cùng một mẫu số sẽ
tránh quy một phần chênh lệch do bulk giãn nở cho gyroid.

Cả hai mẫu giữ 100% nguyên tử trong cụm lớn nhất. Gyroid 80% giữ
được phần lớn chỉ báo lỗ theo phép kiểm tra nhanh. Gyroid 20% vẫn
liên thông nhưng vật liệu phân bố lại, với vùng rỗng lớn hơn đáng
kể ở cùng thể tích. Hai kết quả cho thấy giữ hộp ngăn sự đặc hóa
do thay đổi thể tích nhưng không bảo đảm giữ hình học bên trong.

| Mẫu | Vòng CG | Thế năng sau CG (eV) | Nhiệt độ 0.5 ps cuối NVT (K, trung bình ± SD) | Pxx / Pyy / Pzz trung bình cuối NVT (bar) | Nhiệt độ bước 0 (K) | Pxx / Pyy / Pzz bước 0 (bar) |
|---|---:|---:|---:|---:|---:|---:|
| Gyroid 80% | 57 | −20766.73 | 299.40 ± 3.40 | −23621 / −22214 / −22308 | 301.82 | −24518 / −23327 / −23237 |
| Gyroid 20% | 500 | −4094.74 | 316.38 ± 7.37 | −6044 / −4608 / −6205 | 307.81 | −6424 / −4119 / −5901 |

CG của gyroid 80% dừng theo ngưỡng năng lượng, còn gyroid 20% chạm
giới hạn vòng lặp. Mẫu 20% còn nóng hơn mục tiêu trong cửa sổ cuối,
nên nhiệt độ ở một khung 307.81 K chưa đủ chứng minh cân bằng nhiệt.
Ứng suất kéo dọc dư tức thời lúc bắt đầu kéo là +2.324 và +0.590 GPa.
Trong quá trình kéo, áp suất ngang x/y trung bình của hai mẫu mới
lần lượt là khoảng −54023/−53563 bar và −3530/−3011 bar. Điều này
phù hợp với việc kích thước ngang bị ràng buộc thay vì áp suất ngang
được điều khiển. Xem [bảng so sánh hình học và nhiệt–áp](../results/fixed_box/csv/geometry_comparison.csv).

## 5. Kết quả kéo và giới hạn so sánh

![Đường kéo cũ và mới, ghi rõ điều kiện ngang](../results/fixed_box/figures/stress_strain_comparison.png)

Cả hai lần chạy mới xong 5000 bước ở biến dạng 0.25, giữ đủ 5530 và
1382 nguyên tử. Mỗi đường có 251 điểm thermo và 21 khung quỹ đạo
(bước 0, 250, …, 5000). Thời gian tổng trong log là 1 phút 28 giây
và 17 giây. Không có lần dựng danh sách láng giềng nguy hiểm.
Hai đường liền dùng kích thước ngang cố định. Nét đứt là dữ liệu áp
suất ngang mục tiêu 0 bar của Milestone 2. Bulk được lấy từ dữ liệu
cũ, không chạy lại.

| Mẫu và điều kiện ngang | Độ dốc đầu (GPa) | Chảy offset (GPa) | UTS (GPa) | Ứng suất chảy 20–25% (GPa) | Mềm hóa |
|---|---:|---:|---:|---:|---:|
| Bulk cũ, áp suất mục tiêu 0 bar | 81.85 | 8.08 | 11.81 | 5.37 | 54.56% |
| Gyroid 80% mới, hai cạnh ngang cố định | 82.29 | 4.87 | 8.98 | 6.11 | 31.99% |
| Gyroid 20% mới, hai cạnh ngang cố định | N/A | N/A | N/A | N/A | N/A |

Gyroid 80% mới đạt đỉnh 8.98 GPa tại biến dạng 0.141 và phép fit
đầu có R² = 0.980. Độ dốc gần giá trị bulk nhưng hai thí nghiệm có
ràng buộc ngang khác nhau, và mẫu mới có ứng suất dư đáng kể. Kết
quả offset dựa trên đường fit có hệ số chặn và là ước lượng theo
giao thức này. Gyroid 20% mới có R² = 0.005, nên phép fit và giá trị
offset không có ý nghĩa. Đối với cấu hình **đã tái cấu trúc**, đỉnh
quan sát là 0.698 GPa tại 0.041, trung bình cuối cửa sổ là 0.487 GPa
và chênh lệch tương đối là 30.20%. Các đại lượng quan sát này giữ ở
cột `observed_*`, không gán cho gyroid 20% ban đầu. Hai đỉnh cũ sau
NPT lần lượt là 3.13 và 2.37 GPa. Sự khác biệt giữa các đường không
thể quy riêng cho việc bảo toàn mật độ, do hình học, ứng suất dư và
điều kiện ngang cùng thay đổi.

Đây là hai lần chạy ngắn, mỗi mẫu một seed, không khảo sát hội tụ
hoặc lặp lại. Ảnh chụp bước 0 và chỉ báo lỗ không chứng minh độ bền
hình học theo thời gian. Xem [bảng cơ tính](../results/fixed_box/csv/mechanical_comparison.csv),
[log](../results/fixed_box/logs) và [quỹ đạo nén](../results/fixed_box/trajectories)
cho Milestone 3. Dữ liệu Milestone 2 được giữ nguyên.

# Milestone 3 — Diễn biến vi cấu trúc khi kéo gyroid Cu–Ni

## 1. Dữ liệu và cách chạy

Phân tích cả 21 khung đã lưu của mỗi mẫu gyroid 0.8 và 0.2 từ
Milestone 2.1. Các khung cách nhau 250 bước, tương ứng 0.0125
biến dạng kỹ thuật. Bước 0 là cấu hình sau cân bằng NVT. Dùng
thêm hai file mô hình ban đầu để đo hình học trước cân bằng.
Hai mẫu đều được kéo với hai cạnh ngang cố định. Không chạy thêm
LAMMPS và không dùng đường bulk làm đối chứng vi cấu trúc.

```sh
XDG_CACHE_HOME=/tmp/abc-cache .venv/bin/python -m pip install ovito==3.17.2
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_microstructure.py
```

[Script phân tích](../scripts/analyze_microstructure.py) dùng OVITO
3.17.2. Mỗi khung được đối chiếu bước, ID, loại nguyên tử, điều kiện
tuần hoàn, kích thước ngang và biến dạng. Ứng suất ở khung lệch với
lưới thermo được nội suy tuyến tính theo bước và đánh dấu trong CSV.
Đường chấm trong hình diễn biến dùng toàn bộ các điểm thermo gốc.

## 2. Phương pháp

- **CNA thích nghi** nhận dạng môi trường láng giềng FCC, HCP, BCC
  và icosahedral. `Other` gồm môi trường không khớp mẫu, ví dụ
  nguyên tử gần mặt lỗ, thiếu phối trí hoặc bị biến dạng mạnh.
  Nhãn cục bộ BCC hay HCP riêng lẻ chưa đủ chứng minh chuyển pha.
- **PTM và nhận dạng khuyết tật phẳng** dùng định hướng tinh thể
  cục bộ để phân lớp các nguyên tử giống HCP. Bảng lưu số nguyên tử
  ở lỗi xếp chồng nội tại (ISF), biên song tinh kết hợp, lỗi nhiều
  lớp và nhóm chưa xác định. Tỷ lệ dùng tổng số nguyên tử làm mẫu số.
  Lớp nhiều lớp không được đồng nhất với lỗi xếp chồng ngoại tại (ESF).
- **DXA với mạng tham chiếu FCC** nhận dạng đường lệch và ghi tổng
  chiều dài theo họ vector Burgers, gồm Shockley `1/6<112>`.
  Mật độ đường trong CSV là tổng chiều dài chia cho toàn thể tích
  hộp tức thời, gồm lỗ, với đơn vị Å⁻². Giá trị 0 là không phát hiện
  đường trong khung. Độ tin cậy giảm khi ít vùng có trật tự tinh thể.
- **Hình học lỗ** dùng khoảng cách tuần hoàn đến nguyên tử gần nhất
  trên lưới tâm ô 32³. Báo tỷ lệ điểm xa hơn 4 Å, khoảng cách lớn
  nhất và độ chồng lấp Jaccard với mặt nạ ban đầu tại cùng tọa độ
  phân số. Tỷ lệ điểm là chỉ báo phụ thuộc ngưỡng và kích thước hộp.
  Tính liên thông của **pha rắn** dùng cặp nguyên tử cách nhau tối đa
  3 Å. Cụm rắn lớn nhất không mô tả tính liên thông của mạng lỗ.

```python
strain = (box[2] - reference[2]) / reference[2]
mask = distances > 4
length = lines.attributes["DislocationAnalysis.total_line_length"]
```

## 3. Kết quả đo

| Mẫu | FCC lúc đầu kéo → cuối kéo | Điểm lưới xa >4 Å, ban đầu → đầu kéo → cuối kéo | Khoảng cách cực đại, đầu kéo → cuối kéo (Å) | Khung có đường DXA |
|---|---:|---:|---:|---:|
| Gyroid 0.8 | 61.90% → 23.58% | 0.391% → 0.327% → 6.818% | 4.74 → 7.95 | 21/21 |
| Gyroid 0.2 | 0.00% → 0.00% | 38.080% → 55.783% → 68.024% | 16.57 → 22.18 | 0/21 |

Cả hai mẫu giữ toàn bộ nguyên tử trong một cụm theo tiêu chí 3 Å ở
mọi khung. Ở mẫu 0.8, tổng chiều dài DXA là **120.02 Å ngay trước
khi kéo**. Khung gần đỉnh ứng suất nhất (ε = 0.1375, đỉnh thermo tại
0.141) có 215.82 Å đường lệch, trong đó 204.21 Å thuộc họ Shockley.
Chiều dài tổng đạt giá trị cao nhất quan sát được 229.40 Å ở
ε = 0.1875, rồi còn 118.48 Å ở 0.25. Số nguyên tử được phân loại
ISF tăng từ 49 ở đầu kéo, lên 178 ở khung gần đỉnh, và đạt cực đại
331 ở ε = 0.20. Nhãn biên song tinh xuất hiện lần đầu trong khung
0.0375, sau khung 0.025 chưa có nhãn. Với dữ liệu lấy mẫu hiện tại
chỉ có thể khoanh khoảng, không xác định chính xác thời điểm xuất hiện.

Ở mẫu 0.2, trên 99% nguyên tử được CNA gán `Other` ở mọi khung.
PTM cùng bộ nhận dạng lỗi phẳng không gán ISF, biên song tinh hay
lỗi nhiều lớp. DXA không trích xuất được đường nào. Chiều dài trích
xuất bằng 0 được giữ trong CSV, còn kết luận về mật độ lệch vật lý
là **N/A**. Vùng rỗng tăng kích thước trong khi pha rắn vẫn liên thông,
phù hợp với sự tái sắp xếp hình học đã thấy khi cân bằng. Dữ liệu
hiện có chưa đủ để xác định cơ chế trượt trong mẫu này.

![Diễn biến cấu trúc, khuyết tật, ứng suất và chỉ báo lỗ](../results/microstructure/evolution.png)

![Khung cấu hình của gyroid 0.8](../results/microstructure/gyroid_80_snapshots.png)

![Khung cấu hình của gyroid 0.2](../results/microstructure/gyroid_20_snapshots.png)

Các ảnh giữ cùng góc nhìn và giới hạn trục. Mỗi mẫu có ảnh mô hình
ban đầu, khung bước 0, ba khung quanh đỉnh và khung cuối. Màu nguyên
tử sau cân bằng theo CNA, đường đỏ biểu diễn DXA trong vùng hiển
thị. Đọc số liệu đầy đủ trong [frames.csv](../results/microstructure/frames.csv).

## 4. Diễn giải và giới hạn

Ở mẫu 0.8, FCC giảm, ISF tăng và chiều dài DXA dao động sau đỉnh ứng
suất. Diễn biến này cho thấy các thay đổi cùng xảy ra trong cửa sổ
mềm hóa, chưa đủ để quy sự sụt ứng suất cho một họ lệch cụ thể.
Mẫu 0.2 đã tái cấu trúc trước khi kéo, nên hai đường không đại
diện cho một phép thay đổi riêng mật độ. Quỹ đạo có 21 khung, mỗi
mẫu một seed và điều kiện ngang cố định. Không thể dùng chúng để
kiểm định kết luận rằng gyroid loãng loại bỏ mềm hóa.

CNA, phân loại lỗi phẳng và DXA theo hướng của Hình 5–9 trong bài
*Mechanical behavior of high entropy alloys with gyroid nanostructures*
(Nguyen và cộng sự). Mô hình Cu–Ni hiện tại là gyroid dạng lớp
`|G| ≤ t`, còn bài dùng một miền `G ≤ t` và phân tích thanh–nút.
Hộp Cu–Ni nhỏ hơn, tốc độ kéo nhanh hơn và ràng buộc ngang khác.
Vì vậy các số liệu được diễn giải cho hai quỹ đạo Cu–Ni này.

# Milestone 4 — Đối chứng gyroid một phía và gyroid dạng tấm

## 1. Câu hỏi và thiết kế đối chứng

Bản thảo của Nguyen và cộng sự giữ miền `G ≤ t` để tạo mạng gyroid.
Các mẫu Cu–Ni ở Milestone 1–3 chọn `|G| ≤ t`, tức chọn một lớp
quanh mặt giữa. Milestone này so sánh hai quy tắc cắt ở mật độ tương
đối khoảng 0.8 và 0.2. Với mỗi cặp, giữ cùng số nguyên tử, tỷ lệ
Cu:Ni, ô FCC, thế EAM, quy trình chuẩn bị và ràng buộc ngang.
Dùng lại đường kéo dạng tấm ở Milestone 2.1 và chỉ chạy hai mẫu
một phía mới. Cách này cô lập tốt hơn khác biệt hình học giữa các
mẫu ban đầu, dù quá trình thư giãn có thể tạo cấu hình khác nhau.

## 2. Tạo mẫu một phía

Tính `G = sin(u)cos(v) + sin(v)cos(w) + sin(w)cos(u)` với
`(u, v, w) = 2π(x, y, z)/L` và `L = 42.84 Å`. Xếp vị trí FCC
theo **giá trị có dấu** của G, lấy đúng số vị trí của đối chứng.
Với các điểm đồng hạng ở ngưỡng sau làm tròn 12 chữ số, giữ thứ tự
lưới. Điều này có thể tạo bất đối xứng cục bộ trên mặt cắt và cần
được ghi nhận khi ô chỉ rộng 12a. Dùng lại dãy loại nguyên tử của
mẫu tấm theo thứ tự vị trí được chọn. Hai cấu hình có cùng số Cu/Ni
và thứ tự gán, nhưng nguyên tố có thể nằm ở tọa độ khác nhau.

```python
field = np.sin(x) * np.cos(y) + np.sin(y) * np.cos(z) + np.sin(z) * np.cos(x)
ranked = np.round(field, 12)
order = np.argsort(ranked, kind="stable")
selected = order[:count]
```

| Mẫu | Nguyên tử | Cu / Ni | Mật độ tương đối | Ngưỡng G | Điểm đồng hạng được giữ / tổng |
|---|---:|---:|---:|---:|---:|
| Một phía 0.8 | 5530 | 2765 / 2765 | 0.800058 | +0.933013 | 26 / 96 |
| Một phía 0.2 | 1382 | 691 / 691 | 0.199942 | −0.933013 | 70 / 96 |

Cả hai mạng ban đầu có một cụm thông theo láng giềng FCC tuần
hoàn. Khoảng cách cặp gần nhất là 2.52437 Å. Xem
[metadata mẫu](../results/network_gyroid/models.json).

## 3. Quy trình mô phỏng và phân tích

```sh
XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/generate_network_gyroid.py
.venv/bin/python scripts/run_simulations.py --network-gyroid
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_network_gyroid.py
```

Runner xác minh SHA-256 của thế EAM và dùng lại
[in.tensile_fixed_box](../lammps/in.tensile_fixed_box).
`minimize` chạy CG tối đa 500 vòng, giữ hộp cố định.
`fix nvt` điều nhiệt 300 K trong 3000 bước. Sau khi lưu cạnh
tham chiếu, tiếp tục NVT khi `fix deform` kéo theo z ở
0.05 ps⁻¹ đến 25% và giữ x/y cố định. Bước thời gian 0.001 ps.
Ứng suất dọc hiệu dụng là `−Pzz/10000` GPa, gồm toàn thể tích
hộp, và không trừ ứng suất dư. Thermo mỗi 20 bước, quỹ đạo
mỗi 250 bước từ bước 0. Không dùng lại đường bulk điều áp
ngang trong phép so sánh này.

Phân tích lại cả bốn quỹ đạo bằng cùng bộ CNA, khuyết tật phẳng
và DXA của Milestone 3. Chỉ báo lỗ vẫn là tỷ lệ điểm lưới 32³
xa nguyên tử gần nhất hơn 4 Å. Bổ sung kiểm tra **chu trình xuyên
qua biên tuần hoàn** của cụm rắn lớn nhất, với cạnh nối 3 Å.
Khi duyệt đồ thị, lưu ảnh hộp của từng đỉnh. Nếu cùng một đỉnh
đến được bằng một đường có độ dịch ảnh khác, chu trình quấn
qua hộp theo trục tương ứng. Cụm đơn thuần chạm hai mặt hộp
có thể không có chu trình quấn. Kiểm tra bằng dữ liệu tổng hợp
phân biệt được cụm chỉ cắt qua mép, vòng quấn theo x, và lưới
quấn theo cả xyz.

## 4. Kết quả hình học và vi cấu trúc

Cả hai mô phỏng mới đến 25% biến dạng, giữ đủ nguyên tử và
21 khung mỗi mẫu. CG của mẫu 0.8 và 0.2 dừng theo ngưỡng năng
lượng ở vòng 56 và 164. Nhiệt độ trung bình 0.5 ps cuối NVT
lần lượt là 301.64 K và 301.41 K. Thời gian tổng lần lượt
1 phút 35 giây và 18 giây, với một rank MPI. Không mất nguyên
tử và không có lần dựng danh sách láng giềng nguy hiểm.

| Mẫu | Điểm lưới >4 Å, tạo mẫu → sau NVT → cuối kéo | Khoảng cách cực đại, tạo mẫu → sau NVT → cuối kéo (Å) | FCC sau NVT → cuối kéo | Số khung có DXA |
|---|---:|---:|---:|---:|
| Tấm 0.8 | 0.39% → 0.33% → 6.82% | 4.78 → 4.74 → 7.95 | 61.90% → 23.58% | 21/21 |
| Một phía 0.8 | 3.76% → 3.19% → 13.08% | 5.55 → 5.69 → 8.92 | 80.34% → 29.75% | 12/21 |
| Tấm 0.2 | 38.08% → 55.78% → 68.02% | 8.98 → 16.57 → 22.18 | 0.00% → 0.00% | 0/21 |
| Một phía 0.2 | 57.42% → 58.24% → 64.90% | 14.07 → 14.33 → 15.71 | 32.71% → 20.26% | 5/21 |

Toàn bộ nguyên tử vẫn thuộc cụm lớn nhất ở cả 84 khung theo
ngưỡng 3 Å. Cụm lớn nhất quấn qua cả x, y và z ở ba thời điểm
kiểm tra của mỗi mẫu. Tại 0.2, mẫu một phía có khoảng rỗng lớn
hơn ngay khi tạo, nhưng khoảng cách cực đại tăng ít hơn trong
NVT, 14.07 → 14.33 Å so với 8.98 → 16.57 Å của mẫu tấm. Do đó
so sánh **mức thay đổi từ ban đầu** bổ sung thông tin cho việc
chỉ nhìn kích thước lỗ cuối cùng. Đây vẫn là chỉ báo hình học
phụ thuộc lưới, ngưỡng và độ giãn dọc trục.

DXA của mẫu một phía 0.8 bắt đầu phát hiện đường ở khung
ε = 0.1125 (khung trước ε = 0.10 chưa có đường), đạt tổng
chiều dài cực đại quan sát 453.96 Å. Mẫu một phía 0.2 xuất
hiện đường đầu tiên trong khung ε = 0.075 (khung trước
ε = 0.0625 chưa có), cực đại 9.13 Å. Mẫu tấm 0.2 có rất ít
môi trường tinh thể nhận dạng được. Giá trị không phát hiện
của DXA không xác nhận không có lệch mạng vật lý. Thời điểm
nêu trên là lần nhận dạng trong các khung cách 0.0125 biến
dạng, không phải thời điểm tạo mầm chính xác.

![Hình học hai quy tắc cắt ở ba giai đoạn](../results/network_gyroid/geometry.png)

## 5. So sánh cơ học dưới ràng buộc ngang giống nhau

| Mẫu | Ứng suất dọc bước 0 (GPa) | Độ dốc đầu biểu kiến (GPa) | Chảy offset (GPa) | Đỉnh đo được (GPa) | Biến dạng tại đỉnh | Trung bình 20–25% (GPa) | Giảm tương đối sau đỉnh |
|---|---:|---:|---:|---:|---:|---:|---:|
| Tấm 0.8 | +2.324 | 82.29 | 4.87 | 8.98 | 0.141 | 6.11 | 31.99% |
| Một phía 0.8 | −0.153 | 99.10 | 1.93 | 7.37 | 0.135 | 4.63 | 37.13% |
| Tấm 0.2 | +0.590 | N/A | N/A | 0.698 | 0.041 | 0.487 | 30.20% |
| Một phía 0.2 | +0.400 | N/A | N/A | 0.877 | 0.126 | 0.742 | 15.45% |

Các đại lượng là đáp ứng đo được của từng cấu hình **sau NVT**.
Đặc biệt, đỉnh và trung bình dòng của tấm 0.2 áp dụng cho mẫu đã
tái cấu trúc. Fit tuyến tính 0–2% của cả hai mẫu 0.2 có R² thấp,
nên độ dốc và chảy offset là N/A. Các độ dốc ở 0.8 là độ cứng
dọc biểu kiến vì x/y bị giữ. Ở 0.8, tấm có đỉnh ứng suất tuyệt
đối cao hơn nhưng cũng có ứng suất kéo dư lớn hơn. Mức tăng từ
bước 0 đến đỉnh là 6.66 GPa ở tấm và 7.52 GPa ở mẫu một phía.
Do đó thứ tự của hai đỉnh tuyệt đối không đồng nghĩa với thứ tự
mức tăng ứng suất từ cấu hình cân bằng.

![Ứng suất, chỉ báo lỗ, FCC và DXA của các cặp đối chứng](../results/network_gyroid/comparison.png)

Ở 0.2, mẫu một phía đạt đỉnh muộn hơn và có mức giảm sau đỉnh
nhỏ hơn tấm trong lần chạy này. Vẫn quan sát được giảm ứng suất
sau đỉnh. Hai mức mật độ, một hiện thực hợp kim mỗi mẫu và ô
12a chưa đủ để xác định quy luật theo mật độ. Các thay đổi về
ứng suất dư và hình học sau NVT cùng góp phần vào đáp ứng.
Milestone này chưa đo riêng thể tích thanh và nút, nên chưa
thể quy kết sự khác biệt cho cơ chế thanh–nút của bài tham chiếu.

Lần dựng hình đầu tiên bị lỗi vì Matplotlib cố sửa mảng kích
thước hộp chỉ đọc từ OVITO. Truyền kích thước dưới dạng tuple
khắc phục lỗi. Chỉ chạy lại phân tích trên quỹ đạo đã lưu.

[Bảng cơ học](../results/network_gyroid/csv/comparison.csv) ·
[Bảng hình học](../results/network_gyroid/csv/geometry.csv) ·
[CSV từng khung](../results/network_gyroid/csv/frames.csv) ·
[Log](../results/network_gyroid/logs) ·
[Quỹ đạo mới](../results/network_gyroid/trajectories)

# Milestone 5 — Định lượng vùng nút–thanh và khuyết tật

## 1. Dữ liệu và câu hỏi

Dùng hai mẫu **gyroid một phía** và 42 khung đã lưu ở Milestone 4.
So sánh vùng nút và vùng thanh theo cách phân vùng của mục 3.4,
Hình 10 trong bài của Nguyen và cộng sự. Sử dụng quỹ đạo ở 300 K,
kéo theo z, hai cạnh ngang cố định. Không chạy thêm LAMMPS và
không áp dụng cách phân vùng mạng này lên gyroid dạng tấm.

```sh
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_node_strut.py
```

## 2. Xác định hình học nút và thanh

Trong ô tọa độ phân số, lấy các điểm ở bội lẻ của 1/8 có
`G = −1.5` làm tâm lý tưởng của miền âm. Tám tâm có ba láng
giềng gần nhất qua biên tuần hoàn. Mười hai dây cung nối tâm
có độ dài `L√2/4 = 15.146 Å`, gồm tám dây 45° và bốn dây
90° so với z. Đây là phương của dây cung trong cấu hình lý
tưởng, chưa đo phương của thanh tức thời trong quá trình kéo.

Với mỗi nút, giải bài toán tìm khoảng cách ngắn nhất đến mặt
`G = t` bằng SLSQP với 26 điểm khởi tạo. Cả tám nút cho cùng
bán kính trong sai số kiểm tra. Trong miền rắn lý tưởng,
**hợp** các cầu nội tiếp là vùng nút. Cách lấy hợp tránh đếm
hai lần phần chồng lấn, đặc biệt ở mẫu 0.8 có đường kính
cầu lớn hơn khoảng cách hai tâm kề nhau. Miền rắn ngoài các
cầu được quy về vùng thanh theo dây cung hữu hạn tuần hoàn
gần nhất. Quy tắc dùng khoảng cách, nên nhãn thanh là một
xấp xỉ hình học ở vùng tiếp giáp.

```python
boundary = {"type": "eq", "fun": lambda delta: gyroid_field(node + delta) - threshold}
node_mask = tree.query(positions)[0] <= radius
```

Tính tỷ lệ thể tích trên lưới tâm ô 96³ và 128³ theo mặt
liên tục. Sai khác tỷ lệ nút trong pha rắn giữa hai lưới là
0.006 điểm phần trăm ở 0.8 và 0.30 điểm phần trăm ở 0.2.
Lưới liên tục dùng toàn bộ miền `G ≤ t`, còn mẫu nguyên tử
giữ một phần các điểm bằng ngưỡng để khớp mật độ. Vì vậy tỷ
lệ thể tích lưới và tỷ lệ nguyên tử được báo riêng.

| Mẫu | Bán kính cầu nút (Å) | Nút / thanh (% thể tích pha rắn) | Nút / thanh (% thể tích ô) | Số nguyên tử nút / thanh 45° / thanh 90° |
|---|---:|---:|---:|---:|
| Một phía 0.8 | 13.24 | 79.20 / 20.80 | 63.91 / 16.78 | 4424 / 738 / 368 |
| Một phía 0.2 | 5.31 | 32.89 / 67.11 | 6.35 / 12.96 | 304 / 716 / 362 |

Mẫu 0.8 thiên về nút theo cả hai thước đo. Mẫu 0.2 thiên về
thanh, với 78.00% nguyên tử thuộc vùng thanh so với 67.11%
thể tích liên tục. Chênh lệch này cho thấy ảnh hưởng của
lưới FCC thưa ở ô 12a. Hai mức mật độ chỉ cho phép nhận diện
sự khác nhau ở hai đầu dải, chưa xác định được mật độ chuyển
tiếp ở giữa.

![Phân vùng nguyên tử và dây cung nối tâm lý tưởng](../results/node_strut/regions.png)

## 3. Khuyết tật theo vùng và diễn biến ứng suất

Gán vùng cho từng ID từ mẫu **trước cân bằng**, rồi theo dõi
cùng nhóm nguyên tử trong tất cả các khung. Nhãn cho biết
nguồn gốc hình học của nguyên tử, kể cả khi nó đã dịch chuyển.
Dùng PTM và bộ nhận dạng khuyết tật phẳng của OVITO 3.17.2.
Tỷ lệ theo vùng bằng số nguyên tử thuộc ISF, biên song tinh
kết hợp hoặc lỗi nhiều lớp chia cho **toàn bộ số nguyên tử
của vùng đó**. Nhóm HCP chưa xác định được lưu riêng. Tổng
các lớp qua ba vùng trùng kết quả Milestone 4 cho cả 42 khung,
tạo 126 dòng số liệu.

| Mẫu và khung | Nút | Thanh 45° | Thanh 90° |
|---|---:|---:|---:|
| 0.8, ε = 0.25 | 584 / 4424 (13.20%) | 12 / 738 (1.63%) | 10 / 368 (2.72%) |
| 0.2, ε = 0 | 7 / 304 (2.30%) | 10 / 716 (1.40%) | 1 / 362 (0.28%) |
| 0.2, ε = 0.175 | 7 / 304 (2.30%) | 39 / 716 (5.45%) | 0 / 362 (0.00%) |

Ở 0.8, khung đầu có khuyết tật được gán ở vùng nút là
ε = 0.125, rồi đến thanh 45° ở 0.1375 và thanh 90° ở 0.175.
Đỉnh ứng suất nằm tại 0.135. Sau đỉnh, tỷ lệ vùng nút
tăng rõ và đến cuối kéo nút chứa 584 trên tổng 606 nguyên tử
được nhận dạng là khuyết tật phẳng. Vùng nút chứa 80% nguyên
tử nhưng 96.37% số nguyên tử khuyết tật đã gán ở khung cuối.

Ở 0.2, ba nhóm đã có nhãn khuyết tật ở bước 0, nên thứ tự
phát sinh mới không thể xác định bằng lần xuất hiện đầu.
Sau đỉnh ở ε = 0.126, thanh 45° có tỷ lệ lớn hơn thanh 90°
ở nhiều khung. Ví dụ, tại ε = 0.175, tỷ lệ là 5.45% so với
0%. Kết quả phù hợp với xu hướng khuyết tật tập trung ở
nhóm thanh nghiêng trong lần chạy này. Chưa đo ứng suất cục
bộ hay hướng thanh khi biến dạng, nên chưa kết luận rằng các
thanh nghiêng chịu tải lớn hơn chỉ từ tỷ lệ khuyết tật.

![Ứng suất và tỷ lệ khuyết tật theo vùng. Nét đứt đánh dấu đỉnh ứng suất.](../results/node_strut/fault_evolution.png)

Mô hình 0.8 thiên về nút và giảm ứng suất sau đỉnh 37.13%.
Mô hình 0.2 thiên về thanh và vẫn giảm 15.45% theo chỉ số
Milestone 4. Diễn biến vùng đi cùng xu hướng này nhưng chưa
chứng minh quan hệ nhân quả. Hai mô hình đồng thời khác mật
độ, ứng suất dư và khả năng nhận dạng tinh thể. Dữ liệu chỉ
có một hiện thực hợp kim mỗi mẫu, 21 khung mỗi quỹ đạo và
ràng buộc ngang cố định.

[Bảng hình học](../results/node_strut/geometry.csv) ·
[Dây cung](../results/node_strut/centerlines.csv) ·
[Nhãn theo ID](../results/node_strut/regions_by_atom.csv) ·
[Số liệu từng khung](../results/node_strut/frames_by_region.csv)

# Milestone 6 — So sánh gyroid và cấu trúc rỗng ngẫu nhiên

## 1. Thiết kế đối chứng

Theo mục 3.5 và Hình 11 của bài Nguyen và cộng sự, so sánh gyroid trật
tự với cấu trúc rỗng ngẫu nhiên ở cùng mật độ. Dùng lại hai mẫu gyroid
một phía ở Milestone 4. Hai mẫu mới giữ cùng số nguyên tử, tỷ lệ Cu:Ni,
ô lập phương 42.84 Å, thế EAM và quy trình kéo. Không chạy lại đối chứng
gyroid. Bài tham chiếu tạo cấu trúc ngẫu nhiên bằng phương trình
Cahn–Hilliard phi tuyến. Ở đây dùng trường Gaussian tuần hoàn lọc
phổ để tạo mẫu so sánh nhanh. Bộ lọc ưu tiên độ dài sóng của mode
gyroid, chưa khớp chính xác phân bố đường kính lỗ hay bề dày vật liệu.

## 2. Tạo cấu trúc ngẫu nhiên và kiểm tra hai pha

Trên lưới 24³ trùng với bước nửa hằng số mạng FCC, tạo nhiễu Gaussian,
biến đổi Fourier, nhân với trọng số `exp(−0.5 ((|k| − √2)/0.35)²)`
và đặt mode DC bằng 0. Biến đổi ngược rồi chia cho độ lệch chuẩn
trường. Cắt theo thứ hạng tại các vị trí FCC để lấy đúng số nguyên tử
của gyroid. Dùng cùng một trường ở hai ngưỡng và gán đúng dãy loại
nguyên tử đối chứng theo thứ tự vị trí được giữ.

```python
weights = np.exp(-.5 * ((radius - SHELL_CENTER) / SHELL_WIDTH)**2)
weights[0, 0, 0] = 0
field = np.fft.ifftn(np.fft.fftn(noise) * weights).real
```

Kiểm tra độc lập vị trí giữ lại và vị trí FCC bỏ trống, với bán kính
nối 1.05 lần khoảng cách láng giềng FCC gần nhất. Mỗi tập phải có
một cụm và có chu trình quấn với thành phần khác 0 theo x, y, z.
Duyệt hạt giống từ 2026 và giữ trường đầu tiên thỏa tiêu chí đồng
thời ở hai mật độ. Seed 2040 đạt yêu cầu ở ứng viên thứ 15. Đây là
kiểm tra hình học trước mô phỏng, không dùng đáp ứng kéo để chọn
mẫu. Tính liên thông của các site bỏ trống là chỉ báo rời rạc của
mạng lỗ ban đầu, chưa đo liên thông của lỗ trong quỹ đạo biến dạng.

| Mẫu | Số nguyên tử Cu / Ni | Mật độ tương đối | Ngưỡng trường cao nhất giữ lại |
|---|---:|---:|---:|
| Ngẫu nhiên 0.8 | 2765 / 2765 | 0.800058 | +0.914036 |
| Ngẫu nhiên 0.2 | 691 / 691 | 0.199942 | −0.928693 |

## 3. Mô phỏng và xử lý quỹ đạo

```sh
QT_QPA_PLATFORM=offscreen XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/generate_stochastic_porous.py
.venv/bin/python scripts/run_simulations.py --stochastic-porous
QT_QPA_PLATFORM=offscreen OVITO_THREAD_COUNT=2 XDG_CACHE_HOME=/tmp/abc-cache MPLCONFIGDIR=/tmp/abc-mpl .venv/bin/python scripts/analyze_network_gyroid.py --stochastic-porous
```

Runner xác minh checksum của thế Cu–Ni EAM và tái sử dụng
[in.tensile_fixed_box](../lammps/in.tensile_fixed_box). Cực tiểu hóa CG
tối đa 500 vòng ở thể tích cố định, 3000 bước NVT ở 300 K, sau đó kéo
z trong 5000 bước với x/y cố định. Dùng bước thời gian 0.001 ps,
tốc độ biến dạng 0.05 ps⁻¹, thermo mỗi 20 bước và quỹ đạo mỗi 250
bước. Ứng suất hiệu dụng tính bằng `−Pzz/10000` GPa trên toàn thể
tích hộp. Chỉ số giảm sau đỉnh dùng trung bình ứng suất 20–25% nếu
đỉnh nằm trước cửa sổ này. Giá trị N/A giữ nguyên khi thiếu điều kiện
ước lượng.

Phân tích cả bốn quỹ đạo bằng cùng thước đo của Milestone 4.
So sánh đường kéo, hình thái, tỷ lệ FCC theo CNA và chiều dài lệch
mạng nhận dạng bằng DXA. Chỉ báo lỗ là tỷ lệ điểm trên lưới 32³
cách nguyên tử gần nhất hơn 4 Å. Điều kiện ngang, biến dạng và
thành phần được kiểm tra trước khi tổng hợp.

## 4. Kết quả cơ học

Cả hai mô phỏng mới hoàn thành 5000 bước kéo đến ε = 0.25, giữ
5530 và 1382 nguyên tử, lưu 21 khung mỗi mẫu. CG ở mẫu ngẫu nhiên
0.8 dừng theo ngưỡng năng lượng tại vòng 54. Mẫu 0.2 dừng tại
giới hạn 500 vòng. Nhiệt độ trung bình 0.5 ps cuối NVT lần lượt
là 300.34 K và 300.73 K. Tổng thời gian trên một rank MPI là
1 phút 34 giây và 20 giây. Không có lần dựng danh sách láng giềng
nguy hiểm được báo trong log.

| Mẫu | Ứng suất dư dọc (GPa) | Độ dốc biểu kiến (GPa) | Chảy offset (GPa) | Đỉnh (GPa) | ε tại đỉnh | Trung bình 20–25% (GPa) | Giảm sau đỉnh |
|---|---:|---:|---:|---:|---:|---:|---:|
| Gyroid 0.8 | −0.153 | 99.10 | 1.93 | 7.37 | 0.135 | 4.63 | 37.13% |
| Ngẫu nhiên 0.8 | −0.266 | 95.59 | 1.78 | 7.94 | 0.148 | 5.27 | 33.57% |
| Gyroid 0.2 | +0.400 | N/A | N/A | 0.877 | 0.126 | 0.742 | 15.45% |
| Ngẫu nhiên 0.2 | +0.214 | N/A | N/A | 0.443 | 0.097 | 0.327 | 26.10% |

Ở 0.8, gyroid có độ dốc ban đầu và ứng suất chảy offset cao hơn
một ít, còn mẫu ngẫu nhiên có đỉnh cao hơn khoảng 7.7%. Ở 0.2,
đỉnh gyroid gần gấp đôi mẫu ngẫu nhiên. Nếu trừ ứng suất dư khi
so sánh mức tăng từ bước 0 đến đỉnh, gyroid 0.2 tăng 0.477 GPa
và mẫu ngẫu nhiên tăng 0.229 GPa. Cả hai đường 0.2 có R² thấp
trong vùng fit 0–2%, nên chưa so sánh được độ dốc và giới hạn
chảy offset. Giữ nguyên ứng suất dư trên đồ thị chính.

Mục 3.5 của bài tham chiếu thấy gyroid HEA có đỉnh cao hơn đối
chứng ngẫu nhiên ở cả hai mật độ. Thứ tự đỉnh ở 0.2 của Cu–Ni
phù hợp về chiều, còn 0.8 cho thứ tự ngược lại trong cặp này.
Vật liệu, kiểu tạo lỗ, kích thước ô, tốc độ kéo và điều kiện
biên khác bài gốc. Mỗi họ hình học mới chỉ có một hiện thực
được chọn theo tiêu chí liên thông, nên các kết quả là đối chiếu
giữa các mẫu cụ thể.

## 5. Hình học và vi cấu trúc

| Mẫu | Điểm lưới xa >4 Å, đầu kéo → cuối kéo | Khoảng rỗng cực đại, đầu kéo → cuối kéo (Å) | FCC đầu kéo → cuối kéo | Quấn pha rắn ở 25% |
|---|---:|---:|---:|---|
| Gyroid 0.8 | 3.19% → 13.08% | 5.69 → 8.92 | 80.34% → 29.75% | xyz |
| Ngẫu nhiên 0.8 | 4.86% → 14.39% | 8.55 → 11.98 | 81.14% → 31.63% | xyz |
| Gyroid 0.2 | 58.24% → 64.90% | 14.33 → 15.71 | 32.71% → 20.26% | xyz |
| Ngẫu nhiên 0.2 | 60.57% → 68.16% | 15.30 → 18.83 | 25.47% → 21.13% | yz |

Ở mẫu ngẫu nhiên 0.2, pha rắn vẫn là một cụm tại 25% nhưng
không còn chu trình quấn theo x theo bán kính nối 3 Å. Duy
trì một cụm và duy trì đường quấn theo mỗi phương là hai
đặc trưng khác nhau. Kiểm tra ba cấu hình chỉ cho biết sự
thay đổi xảy ra giữa đầu và cuối kéo. Chưa đo trực tiếp
vai trò của mất quấn x đối với đỉnh ứng suất dọc z.

DXA nhận dạng đường ở 16/21 khung ngẫu nhiên 0.8 và 4/21
khung ngẫu nhiên 0.2, so với 12/21 và 5/21 ở gyroid. Vì phần
FCC của các mẫu loãng đã thấp từ đầu kéo, độ dài nhận dạng
không nên dùng như số đo toàn bộ lệch mạng vật lý.

![So sánh hình học qua ba giai đoạn](../results/stochastic_porous/geometry.png)

![So sánh đường kéo, lỗ, FCC và DXA](../results/stochastic_porous/comparison.png)

[Bảng cơ học](../results/stochastic_porous/csv/comparison.csv) ·
[Bảng hình học](../results/stochastic_porous/csv/geometry.csv) ·
[CSV từng khung](../results/stochastic_porous/csv/frames.csv) ·
[Log](../results/stochastic_porous/logs) ·
[Quỹ đạo mới](../results/stochastic_porous/trajectories)
