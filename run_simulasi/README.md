# Studi Simulasi 100 Replikasi — Regresi Semiparametrik Birespon Deret Fourier

Folder ini berisi skrip studi simulasi otomatis **100 replikasi** untuk model Regresi Semiparametrik Birespon dengan Pendekatan Deret Fourier ($p = 1$, $r = 1$).

## Spesifikasi Simulasi

| Parameter | Nilai |
| :--- | :--- |
| Ukuran sampel ($n$) | `25`, `50`, `100` |
| Variabel | $Y_1, Y_2$ (respon), $x_1$ (parametrik), $z_1$ (Fourier) |
| Distribusi prediktor | $x_1 \sim \text{Uniform}(0, 2)$, $z_1 \sim \text{Uniform}(0, 2)$ |
| Varians & Korelasi ($\Sigma$) | $v_1 = 1$, $v_2 = 1$, $\rho \in \{0,\; 0.5,\; 0.9\}$ |
| Parameter osilasi ($s$ / $k$) | `1`, `2`, `3` |
| Jumlah replikasi | `100` kali otomatis (`set.seed(123)`) |

**Model Pembangkitan Data:**
- $y_{1i} = 0.0413 + 0.326\, x_{1i} - 1.50\, z_{1i} - \cos(6\pi z_{1i}) + \varepsilon_{1i}$
- $y_{2i} = -1.015 + 0.939\, x_{1i} - 1.75\, z_{1i} - 1.2\cos(6\pi z_{1i}) + \varepsilon_{2i}$
- $(\varepsilon_{1i}, \varepsilon_{2i}) \sim N_2(\mathbf{0}, \Sigma)$

## Cara Menjalankan di Posit Cloud / RStudio

1. Buka folder `run_simulasi/` sebagai working directory (atau jalankan dari root project dengan `source("run_simulasi/simulasi_100_replikasi.R")`).
2. Jalankan `simulasi_100_replikasi.R` (atau Knit `simulasi_100_replikasi.Rmd`).
3. Seluruh 100 replikasi untuk semua kombinasi (`3 n × 3 ρ × 3 k = 27 skenario`) selesai dalam **< 10 detik** di Posit Cloud Free Plan.

## Output yang Dihasilkan (`output_simulasi/`)

1. **`Hasil_Simulasi_100_Replikasi.xlsx`** (1 file Excel lengkap dengan 6 sheet):
   - `Tabel_GCV` — Rata-rata GCV format tabel menyamping (`Korelasi`, `Osilasi`, `n = 25`, `n = 50`, `n = 100`)
   - `Tabel_MSE` — Rata-rata MSE format tabel menyamping
   - `Tabel_R2_Y1` & `Tabel_R2_Y2` — Rata-rata $R^2$ per respon
   - `Ringkasan_Mean_SD` — Mean dan Standar Deviasi dari 100 replikasi
   - `Detail_100_Replikasi` — Seluruh 2.700 baris hasil replikasi ke-1 s/d ke-100
2. **File CSV:** `01_tabel_gcv_100rep.csv`, `02_tabel_mse_100rep.csv`, `03_ringkasan_mean_sd_100rep.csv`, dan `04_detail_100_replikasi.csv`.
