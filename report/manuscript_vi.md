---
title: "Đáp ứng kéo của hợp kim Cu–Ni có cấu trúc gyroid nano"
subtitle: "Nghiên cứu thăm dò bằng động lực học phân tử"
lang: vi
papersize: a4
header-includes:
  - \renewcommand{\topfraction}{0.90}
  - \renewcommand{\textfraction}{0.08}
  - \renewcommand{\floatpagefraction}{0.72}
---

## Tóm tắt

Nghiên cứu khảo sát mối liên hệ giữa hình học lỗ rỗng và đáp ứng kéo của hợp kim FCC Cu₅₀Ni₅₀ bằng động lực học phân tử. Ba hình học, gồm gyroid dạng tấm, gyroid một phía và cấu trúc rỗng ngẫu nhiên, được so sánh theo cặp ở mật độ tương đối 0,8 và 0,2. Tất cả phép so sánh chính dùng chung hộp cạnh 42,84 Å, thế nhúng nguyên tử Cu–Ni, cân bằng NVT ở 300 K và kéo đến biến dạng kỹ thuật 0,25 với kích thước ngang cố định. Thử nghiệm NPT ban đầu làm hai mẫu dạng tấm co thể tích lần lượt 14,83% và 59,56%. Cân bằng giữ hộp ngăn sự tăng mật độ toàn hộp, nhưng mẫu tấm 0,2 vẫn tái cấu trúc đáng kể. Trong cặp gyroid một phía và mẫu ngẫu nhiên, đỉnh ứng suất của gyroid cao hơn ở mật độ 0,2 (0,877 so với 0,443 GPa) và thấp hơn ở mật độ 0,8 (7,37 so với 7,94 GPa). Phân vùng hình học cho thấy mẫu một phía 0,8 thiên về nút, với 79,20% thể tích pha rắn thuộc vùng nút, còn mẫu 0,2 thiên về thanh, với 67,11% thuộc vùng thanh. Sự phân bố khuyết tật phẳng khác nhau giữa các vùng. Các kết quả mô tả những cấu hình đã mô phỏng và chưa đủ để khẳng định quy luật theo mật độ hay cơ chế nhân quả của mềm hóa.

**Từ khóa** — Cu–Ni, gyroid, động lực học phân tử, khuyết tật xếp chồng, cấu trúc rỗng.

## 1. Giới thiệu

Trong kim loại xốp nano, cách sắp xếp pha rắn có thể làm thay đổi đường truyền tải và vị trí tích lũy khuyết tật dù mật độ trung bình giống nhau. Gyroid cung cấp một hình học tuần hoàn để khảo sát ảnh hưởng này. Nguyen và cộng sự [1] dùng động lực học phân tử để liên hệ mật độ tương đối, phân bố thanh–nút và diễn biến lệch mạng trong gyroid hợp kim entropy cao, đồng thời so sánh với mẫu rỗng ngẫu nhiên.

Nghiên cứu này dùng Cu₅₀Ni₅₀ làm hệ nhị nguyên thăm dò. Ba câu hỏi được khảo sát. Thứ nhất, kích thước hộp và hình học lỗ thay đổi thế nào trong cân bằng? Thứ hai, quy tắc cắt gyroid và tính tuần hoàn ảnh hưởng thế nào đến đáp ứng kéo ở cùng mật độ? Thứ ba, khuyết tật phẳng được nhận dạng ở vùng nút và vùng thanh ra sao trong các quỹ đạo đã lưu? Cấu hình, các bước xử lý và dữ liệu thô được lưu cùng mã để có thể tái lập phép so sánh.

## 2. Phương pháp

### 2.1. Mô hình nguyên tử và hình học

Ô ban đầu gồm $12\times12\times12$ ô FCC quy ước, hằng số mạng $a=3{,}57$ Å, cạnh $L=42{,}84$ Å và 6.912 vị trí mạng. Mẫu ở mật độ tương đối danh nghĩa 0,8 và 0,2 lần lượt giữ 5.530 và 1.382 nguyên tử, chia đều Cu và Ni. Do thành phần và thể tích ban đầu giống nhau, mật độ tương đối ban đầu bằng tỷ số số nguyên tử với mẫu khối. Các giá trị thực theo số vị trí giữ lại là 0,800058 và 0,199942.

Đặt $u=2\pi x/L$, $v=2\pi y/L$ và $w=2\pi z/L$. Trường gyroid tuần hoàn được tính theo

$$
G=\sin u\cos v+\sin v\cos w+\sin w\cos u.
$$

Dạng tấm giữ các vị trí có $|G|$ nhỏ nhất. Dạng một phía giữ các vị trí có $G$ nhỏ nhất, tương ứng miền $G\leq t$ trong bài tham chiếu, với cắt đồng hạng theo thứ tự lưới để khớp số nguyên tử. Đối chứng ngẫu nhiên dùng nhiễu Gaussian trên lưới tuần hoàn $24^3$, lọc Fourier quanh số sóng $\sqrt{2}$ với bề rộng 0,35 theo đơn vị mode của hộp rồi cắt theo thứ hạng tại các vị trí FCC. Dùng cùng seed hình học 2040 ở cả hai mật độ. Đây là seed đầu tiên trong dãy từ 2026 thỏa điều kiện liên thông ban đầu cho cả vị trí giữ và vị trí bỏ trống. Tiêu chí được áp dụng trước khi chạy kéo. Phương pháp lọc phổ này là một xấp xỉ hình học và khác phương trình Cahn–Hilliard trong [1].

### 2.2. Quy trình mô phỏng và phép đo cơ học

Mô phỏng dùng LAMMPS [2] với thế EAM Cu–Ni của Onat và Durukanoğlu [3], điều kiện tuần hoàn theo cả ba phương và bước thời gian 0,001 ps. Quy trình đối chứng chính gồm tối đa 500 vòng cực tiểu hóa gradient liên hợp ở hộp cố định, 3.000 bước NVT ở 300 K, rồi 5.000 bước kéo theo z ở tốc độ biến dạng kỹ thuật 0,05 ps⁻¹. Trong khi kéo, bộ điều nhiệt NVT được giữ còn $L_x$ và $L_y$ cố định. Thử nghiệm NPT trước đó dùng 1.000 bước NVT và 2.000 bước NPT đẳng hướng ở áp suất mục tiêu 0 bar. Các đường kéo của thử nghiệm NPT và mẫu khối điều khiển áp suất ngang với mục tiêu 0 bar, nên chỉ dùng để mô tả riêng hiệu ứng của quy trình chuẩn bị và điều kiện tải.

Biến dạng là $\epsilon=(L_z-L_{z0})/L_{z0}$ với $L_{z0}$ lấy ngay sau cân bằng. Ứng suất kéo hiệu dụng là $\sigma=-P_{zz}/10000$ GPa, trong đó $P_{zz}$ tính bằng bar và dùng toàn bộ thể tích hộp tức thời, kể cả lỗ. Ứng suất dư ở bước 0 được giữ trong đường cong. Độ dốc biểu kiến dùng hồi quy trong khoảng 0–2% biến dạng và chỉ báo cáo khi hệ số góc dương, $R^2\geq0{,}90$. Độ dốc với kích thước ngang cố định phản ánh đáp ứng bị ràng buộc ngang. Điểm chảy 0,2% dùng đường offset của phép fit và yêu cầu giao cắt duy trì. Đỉnh là giá trị lớn nhất trong các điểm thermo lấy mỗi 20 bước. Tỷ lệ giảm sau đỉnh bằng $100(\sigma_{\max}-\bar\sigma_{20\text{–}25\%})/\sigma_{\max}$ khi đỉnh dương nằm trước cửa sổ 20–25%. Quỹ đạo lưu mỗi 250 bước, từ bước 0 đến 5.000, cho 21 khung mỗi lần chạy.

### 2.3. Hình học lỗ và vi cấu trúc

Chỉ báo lỗ lớn là tỷ lệ điểm trên lưới $32^3$ cách nguyên tử gần nhất hơn 4 Å theo điều kiện tuần hoàn. Đồ thị pha rắn nối các cặp trong bán kính 3 Å. Độ dịch ảnh hộp trên các chu trình được dùng để phát hiện mạng quấn quanh hộp. Hai phép đo phản ánh những khía cạnh khác nhau của hình học. Chỉ báo lỗ phụ thuộc ngưỡng và độ phân giải lưới.

OVITO 3.17.2 [4] được dùng cho CNA thích nghi, PTM kết hợp nhận dạng khuyết tật phẳng và DXA. Các nhãn cục bộ FCC, HCP và *Other* là kết quả phân loại môi trường láng giềng. Nhóm *Other* có thể bao gồm nguyên tử mặt lỗ hoặc môi trường biến dạng. Tổng chiều dài đường DXA trên thể tích hộp dùng để mô tả phần nhận dạng được. Giá trị không phát hiện cần được diễn giải cùng tỷ lệ môi trường tinh thể.

Với gyroid một phía, tám tâm lý tưởng được lấy tại các điểm ứng với $G=-1{,}5$ trên lưới phần tám. Vùng nút là hợp các cầu nội tiếp có bán kính bằng khoảng cách ngắn nhất từ tâm đến mặt mức $G=t$. Phần rắn còn lại được gán vào vùng thanh theo dây cung tuần hoàn gần nhất, với hai hướng 45° và 90° so với z. Tỷ lệ thể tích tính trên lưới $128^3$ và kiểm tra với $96^3$. Nhãn của mỗi nguyên tử lấy ở mô hình trước cân bằng và được giữ theo ID. Tỷ lệ khuyết tật theo vùng dùng tổng số nguyên tử của chính vùng đó làm mẫu số.

## 3. Kết quả

### 3.1. Cân bằng và ảnh hưởng của quy tắc cắt gyroid

NPT làm mật độ tương đối của hai gyroid dạng tấm tăng từ 0,800 và 0,200 lên 0,963 và 0,507 so với mẫu khối sau NPT. Hai hộp co 14,83% và 59,56% thể tích. Kết quả này cho thấy nhiệt độ và áp suất mục tiêu giống nhau vẫn có thể dẫn đến hình học cuối rất khác khi hộp được phép co. Giữ hộp trong NVT duy trì mật độ toàn hộp, song mẫu tấm 0,2 vẫn tái sắp xếp. Khoảng cách cực đại đến nguyên tử gần nhất tăng từ 8,98 lên 16,57 Å ở mẫu tấm, trong khi mẫu một phía cùng mật độ thay đổi từ 14,07 lên 14,33 Å. Hai giá trị ban đầu khác nhau, nên mức thay đổi trước–sau là phép đối chiếu phù hợp hơn chỉ nhìn giá trị cuối.

Khi kéo ở cùng điều kiện ngang, đỉnh ứng suất của dạng tấm và một phía lần lượt là 8,98 và 7,37 GPa ở mật độ 0,8. Hai giá trị ứng suất dư tương ứng là +2,324 và $-0{,}153$ GPa. Mức tăng từ bước 0 đến đỉnh lần lượt là 6,66 và 7,52 GPa, cho thấy việc chỉ nhìn đỉnh tuyệt đối có thể che khuất ảnh hưởng của trạng thái ban đầu. Ở mật độ 0,2, dạng tấm đã tái cấu trúc đạt đỉnh 0,698 GPa, còn dạng một phía đạt 0,877 GPa. Các giá trị này thuộc về cấu hình thực tế sau cân bằng. Hình 1 minh họa sự khác nhau về hình thái. Nguồn số liệu gồm đối chứng giữ hộp và bảng so sánh quy tắc cắt. [Milestone 2.1](https://github.com/binhgiangday/abc/blob/milestone-6/results/fixed_box/csv/geometry_comparison.csv) · [Milestone 4](https://github.com/binhgiangday/abc/blob/milestone-6/results/network_gyroid/csv/comparison.csv)

![Hình học dạng tấm và một phía lúc tạo mẫu, sau NVT và ở 25% biến dạng. Màu phân biệt hai quy tắc cắt.](../results/network_gyroid/geometry.png){width=69%}

### 3.2. Phân bố nút–thanh và khuyết tật

Mẫu một phía 0,8 có bán kính cầu nút 13,24 Å, với 79,20% thể tích pha rắn thuộc vùng hợp các cầu. Mẫu 0,2 có bán kính 5,31 Å và 67,11% thể tích pha rắn thuộc vùng thanh. Trong mẫu 0,8, OVITO gán khuyết tật phẳng ở nút từ khung $\epsilon=0{,}125$, trong khi đỉnh ứng suất nằm ở 0,135. Tại 25% biến dạng, 13,20% nguyên tử có nhãn gốc thuộc vùng nút được gán ISF, biên song tinh kết hợp hoặc lỗi nhiều lớp. Tỷ lệ tương ứng là 1,63% và 2,72% ở nhóm thanh 45° và 90°. Nút chứa 80% nguyên tử nhưng chiếm 584 trong 606 nguyên tử được gán khuyết tật phẳng ở khung cuối.

Mẫu một phía 0,2 đã có nguyên tử được gán khuyết tật ở cả ba vùng ngay tại bước 0. Tại $\epsilon=0{,}175$, nhóm thanh 45° có tỷ lệ 5,45%, so với 0% tại nhóm thanh 90°. Đây là khác biệt về tỷ lệ nhận dạng theo vùng, với nhãn dựa trên vị trí ban đầu. Các khung cách nhau 0,0125 biến dạng nên chưa xác định được thời điểm phát sinh chính xác. Hình 2 đối chiếu sự tiến triển của khuyết tật với đường kéo. Phép phân tích chưa đo ứng suất cục bộ hay hướng thanh tức thời. [Phân vùng và thống kê theo khung](https://github.com/binhgiangday/abc/blob/milestone-6/results/node_strut/frames_by_region.csv)

![Ứng suất và tỷ lệ nguyên tử được gán khuyết tật phẳng theo vùng gốc. Đường nét đứt đánh dấu biến dạng tại đỉnh ứng suất.](../results/node_strut/fault_evolution.png){width=95%}

### 3.3. Đối chứng rỗng ngẫu nhiên

Hai mẫu ngẫu nhiên mới đều đạt 25% biến dạng mà không mất nguyên tử. Ở mật độ 0,8, gyroid có độ dốc ban đầu và mức chảy offset cao hơn một ít, còn đỉnh ứng suất của mẫu ngẫu nhiên lớn hơn khoảng 7,7%. Ở mật độ 0,2, đỉnh của gyroid gần gấp đôi mẫu ngẫu nhiên. Mức tăng ứng suất từ bước 0 đến đỉnh ở cặp 0,2 là 0,477 GPa ở gyroid và 0,229 GPa ở mẫu ngẫu nhiên. Các phép fit đầu ở cả hai mẫu 0,2 có $R^2$ thấp, do đó độ dốc và chảy offset được báo N/A.

| Mẫu | Độ dốc | Chảy | Đỉnh | $\epsilon$ tại đỉnh | Cuối | Giảm sau đỉnh |
|:---|---:|---:|---:|---:|---:|---:|
| Gyroid 0,8 | 99,10 | 1,93 | 7,37 | 0,135 | 4,63 | 37,13% |
| Ngẫu nhiên 0,8 | 95,59 | 1,78 | 7,94 | 0,148 | 5,27 | 33,57% |
| Gyroid 0,2 | N/A | N/A | 0,877 | 0,126 | 0,742 | 15,45% |
| Ngẫu nhiên 0,2 | N/A | N/A | 0,443 | 0,097 | 0,327 | 26,10% |

: Đáp ứng kéo của các cặp giữ cố định hai cạnh ngang. “Chảy” là ứng suất chảy offset 0,2%; “cuối” là trung bình trên khoảng biến dạng 20–25%. Đơn vị ứng suất và độ dốc là GPa.

Mẫu ngẫu nhiên 0,2 còn là một cụm rắn tại 25% biến dạng, nhưng phép kiểm tra tại khung cuối không phát hiện chu trình quấn theo x. Gyroid 0,2 giữ chu trình theo cả ba trục ở khung đó. Tại 25%, chỉ báo lỗ lớn là 68,16% ở mẫu ngẫu nhiên 0,2 và 64,90% ở gyroid. Hình 3 đặt các chỉ báo hình học và vi cấu trúc cạnh đường kéo. Sự thay đổi đường quấn và kích thước lỗ cung cấp bằng chứng về tái tổ chức hình học; chúng chưa xác định nguyên nhân của sự khác nhau về đỉnh ứng suất. [Kết quả cơ học](https://github.com/binhgiangday/abc/blob/milestone-6/results/stochastic_porous/csv/comparison.csv) · [Kiểm tra hình học](https://github.com/binhgiangday/abc/blob/milestone-6/results/stochastic_porous/csv/geometry.csv)

![Đường kéo, chỉ báo lỗ, tỷ lệ FCC và tổng chiều dài đường DXA nhận dạng được cho hai cặp cùng mật độ. Dấu × ở hàng lỗ là cấu hình trước cân bằng.](../results/stochastic_porous/comparison.png){width=81%}

## 4. Thảo luận

Dữ liệu cho thấy mật độ toàn hộp và ổn định hình thái phải được xem cùng nhau. NPT cho phép co hộp, dẫn đến đặc hóa rõ ở các mẫu tấm. NVT giữ thể tích toàn hộp nhưng vẫn cho nguyên tử tái sắp xếp. Do đó, điều kiện giữ hộp thích hợp để duy trì đối chứng về mật độ tổng, đồng thời cần kiểm tra hình học và ứng suất dư trước khi kéo. Độ dốc bị ràng buộc ngang trong phép so sánh chính không được dùng để suy ra quy luật mô đun chuẩn hóa với mẫu khối điều áp ngang.

Sự tập trung khuyết tật tại nút ở 0,8 và tại nhóm thanh nghiêng trong một số khung của 0,2 phù hợp định tính với vai trò của hình học nút–thanh. Tuy nhiên, mật độ, trạng thái sau NVT và khả năng nhận dạng tinh thể đồng thời khác nhau. Nhãn vùng giữ theo ID và chỉ hai mật độ chưa đủ để xác định mật độ chuyển tiếp hay kiểm tra cơ chế nhân quả của mềm hóa. Ở cặp ngẫu nhiên, thứ tự đỉnh ứng suất phù hợp về chiều với [1] ở 0,2 và đảo chiều ở 0,8. So sánh này chịu ảnh hưởng của hợp kim, phương pháp tạo lỗ, kích thước ô, tốc độ kéo và điều kiện ngang khác nhau.

Mỗi họ hình học có một hiện thực ở mỗi mật độ, hộp chỉ chứa một chu kỳ gyroid và tốc độ kéo là $5\times10^{10}$ s⁻¹. Mẫu ngẫu nhiên 0,2 cũng chạm giới hạn vòng cực tiểu hóa. Kết quả vì vậy giới hạn ở các cấu hình và quy trình đã mô phỏng. Những khẳng định về xu hướng chung cần lặp lại với các hiện thực độc lập, nhiều kích thước hộp và tiêu chí tương đương về phân bố lỗ.

## 5. Kết luận

1. Cân bằng NPT làm hai gyroid dạng tấm đặc hóa đáng kể. Cân bằng giữ hộp duy trì mật độ tổng, nhưng mẫu tấm 0,2 vẫn đổi hình học lỗ mạnh.
2. Phân vùng cho thấy gyroid một phía 0,8 thiên về nút, còn 0,2 thiên về thanh. Tỷ lệ khuyết tật theo vùng thay đổi trong cửa sổ sau đỉnh và cần diễn giải cùng giới hạn nhận dạng và nhãn vùng gốc.
3. Trong các cặp cùng mật độ và điều kiện kéo, gyroid một phía có đỉnh cao hơn mẫu ngẫu nhiên ở 0,2 và thấp hơn ở 0,8. Dữ liệu hiện có hỗ trợ so sánh từng cặp, chưa xác lập ưu thế chung của một hình học.

## Dữ liệu và khả năng tái lập

Cấu hình chạy, lệnh, phương trình xử lý và kết quả từng giai đoạn được ghi trong [hướng dẫn tái lập](https://github.com/binhgiangday/abc/blob/milestone-6/report/step_by_step.md). Kho dữ liệu gồm mô hình tạo bằng mã, log LAMMPS, CSV, hình và quỹ đạo nén; bảng và hình trong bản thảo được tổng hợp từ các kết quả Milestone 1–6. [Kho GitHub](https://github.com/binhgiangday/abc/tree/milestone-6) · [Cấu hình chạy](https://github.com/binhgiangday/abc/blob/milestone-6/config.yaml)


ewpage

## Tài liệu tham khảo

1. V.-L. Nguyen, M.-Q. Doan, D. T. H. Hue, V.-H. Dinh và L. V. Lich, *Mechanical behavior of high entropy alloys with gyroid nanostructures*, bản thảo tham chiếu, 2024, mục 2 và 3.2–3.5.
2. A. P. Thompson và cộng sự, *LAMMPS — a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales*, Computer Physics Communications 271 (2022), 108171. [DOI](https://doi.org/10.1016/j.cpc.2021.108171)
3. B. Onat và S. Durukanoğlu, *An optimized interatomic potential for Cu–Ni alloys with the embedded-atom method*, Journal of Physics: Condensed Matter 26 (2014), 035404. Tệp `CuNi_v2.eam.alloy`. [DOI](https://doi.org/10.1088/0953-8984/26/3/035404) · [NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/entry/2013--Onat-B-Durukanoglu-S--Cu-Ni/2013--Onat-B--Cu-Ni--LAMMPS--ipr2.html)
4. A. Stukowski, *Visualization and analysis of atomistic simulation data with OVITO — the Open Visualization Tool*, Modelling and Simulation in Materials Science and Engineering 18 (2010), 015012. [DOI](https://doi.org/10.1088/0965-0393/18/1/015012)
