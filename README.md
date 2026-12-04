# MANOVA: chất lượng cà phê theo vùng xuất xứ

Tiểu luận cuối kỳ môn **Phân tích thống kê nhiều chiều** – Trường ĐH Công Thương TP.HCM (HUIT) – Nhóm 01.

Đề tài: dùng MANOVA một nhân tố (tiêu chuẩn Wilks' Lambda) để kiểm tra 4 vùng trồng cà phê
(Đắk Lắk, Lâm Đồng, Sơn La, Quảng Trị) có khác biệt về 6 chỉ tiêu chất lượng hay không:
Caffeine, Moisture (độ ẩm), pH, TDS, Fragrance, Aftertaste.

> **Lưu ý:** dữ liệu trong repo là dữ liệu **mô phỏng** (240 mẫu, có ô thiếu và ngoại lai),
> dùng để minh họa quy trình phân tích, không phải số liệu đo thực tế.

## Cấu trúc thư mục

| File / thư mục | Nội dung |
|---|---|
| `manova_cafe.py` | Code phân tích đầy đủ (tiền xử lý, kiểm tra giả định, MANOVA, post-hoc, vẽ hình) |
| `data_coffee_origin.xlsx` | Dữ liệu đầu vào (240 quan trắc) |
| `data_clean.csv` | Dữ liệu sau khi làm sạch (n = 231), do code tự tạo ra |
| `fig/` | Thư mục chứa các hình do code vẽ |

## Cách chạy

### 1. Cài Python
Cần Python 3.9 trở lên. Tải tại https://www.python.org/downloads/
(Windows: nhớ tick ô **Add Python to PATH**).

Kiểm tra: `python3 --version` (macOS/Linux) hoặc `python --version` (Windows).

### 2. Tải code về
```
git clone https://github.com/dinhkien312/projectmanovacf-pptknc.git
cd projectmanovacf-pptknc
```
Hoặc bấm nút **Code → Download ZIP** trên GitHub, giải nén rồi mở thư mục đó.

### 3. Cài thư viện
macOS / Linux:
```
pip3 install numpy pandas scipy matplotlib seaborn openpyxl
```
Windows:
```
pip install numpy pandas scipy matplotlib seaborn openpyxl
```
Nếu macOS báo lỗi `externally-managed-environment`, dùng:
```
python3 -m pip install --break-system-packages numpy pandas scipy matplotlib seaborn openpyxl
```

### 4. Chạy
Đứng trong thư mục dự án (nơi có file `manova_cafe.py` và `data_coffee_origin.xlsx`):

macOS / Linux:
```
mkdir -p fig
python3 manova_cafe.py
```
Windows:
```
mkdir fig
python manova_cafe.py
```

### 5. Chạy bằng VS Code
1. Mở thư mục dự án bằng **File → Open Folder**.
2. Cài extension **Python** (Microsoft).
3. `Cmd/Ctrl + Shift + P` → **Python: Select Interpreter** → chọn Python 3.
4. Mở `manova_cafe.py`, bấm nút ▶ **Run Python File**.

## Kết quả mong đợi

Terminal in ra lần lượt các bảng từ Bảng 3.1 đến Bảng 4.4 của bài tiểu luận. Các số chính:

- n = 240 → 234 (bỏ dòng thiếu) → 231 (bỏ 3 ngoại lai)
- Wilks' Λ = 0.09735, F(18; 628.40) = 44.638, p < 0.001 → bác bỏ H₀
- Box's M: p = 0.0908 (không bác bỏ, giả định đồng nhất hiệp phương sai thỏa)

Hình được lưu trong `fig/`: `Hinh_3_1_QQ.png`, `Hinh_4_1_Boxplot.png`, `Hinh_4_2_Heatmap.png`,
`Hinh_4_3_Pairplot.png`, `Hinh_4_4_Elip.png`, `Hinh_4_5_Canonical.png`.

## Dùng dữ liệu của bạn

Thay `data_coffee_origin.xlsx` bằng file của bạn (giữ tên file, hoặc sửa dòng `pd.read_excel(...)` trong code).
Sheet đầu tiên cần có hàng tiêu đề với đúng 8 cột:

`ID, Region, Caffeine, Moisture, pH, TDS, Fragrance, Aftertaste`

Tên vùng trong cột `Region` phải khớp từng chữ với danh sách `vung` ở đầu file `manova_cafe.py`.
Ô thiếu để trống, code sẽ tự loại.

## Lỗi thường gặp

| Lỗi | Cách xử lý |
|---|---|
| `command not found: python` (macOS) | Dùng `python3` thay cho `python` |
| `ModuleNotFoundError` | Cài lại thư viện ở bước 3 |
| `FileNotFoundError: data_coffee_origin.xlsx` | Chạy sai thư mục, hãy `cd` vào thư mục dự án |
| Lỗi khi lưu hình | Chưa tạo thư mục `fig` |
| Không thấy hình hiện lên | Bình thường, hình chỉ được lưu thành file trong `fig/` |

## Thư viện sử dụng
numpy, pandas, scipy, matplotlib, seaborn, openpyxl. Các thống kê (Mardia, Box's M, Wilks, Pillai, Hotelling T²)
được cài đặt trực tiếp theo công thức, không dùng statsmodels.
