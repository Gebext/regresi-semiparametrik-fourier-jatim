# Regresi Semiparametrik Birespon Deret Fourier — Jawa Timur (2025)

Repositori ini berisi **dataset**, **source code R** (siap dijalankan langsung di **Posit Cloud / RStudio** maupun Google Colab), **hasil output CSV**, dan **dokumentasi lengkap bergaya Lampiran tesis** untuk pemodelan **Regresi Semiparametrik Birespon Deret Fourier** serta pembanding **Regresi Parametrik Birespon**.

- **Unit Observasi:** 38 Kabupaten/Kota Provinsi Jawa Timur ($n = 38$)
- **Variabel Respon (Birespon, $q = 2$):**
  - $Y_1$: Persentase Penduduk Miskin (%)
  - $Y_2$: Gini Ratio (2025)
- **Variabel Prediktor (3 Variabel):**
  - $Z_1$: Rata-rata Lama Sekolah / RLS (Tahun)
  - $Z_2$: Tingkat Pengangguran Terbuka / TPT (%)
  - $Z_3$: PDRB per Kapita 2025 (Juta Rp)
---

## Struktur Repositori

```text
.
├── README.md                                  # Dokumentasi utama proyek
├── project.Rproj                              # Konfigurasi RStudio / Posit Cloud Project
├── data/
│   ├── Dataset_Miss_Nissa_Jatim.xlsx          # Dataset master (Data_Penelitian, Data_Mentah, Keterangan)
│   └── Dataset_Miss_Nissa_Jatim.csv           # Versi CSV dari sheet Data_Penelitian
├── src/
│   ├── Miss_Nissa_source_code.R               # Script R utama (klik Source di Posit Cloud)
│   ├── Miss_Nissa_source_code.Rmd             # R Notebook (jalankan per sel di Posit Cloud)
│   └── Miss-Nissa-source-code.ipynb           # Jupyter / Google Colab Notebook (kernel R)
├── output_csv/
│   ├── 01_tabel_gcv_osilasi_123.csv           # Nilai GCV osilasi K = 1, 2, 3 untuk S1, S2, S3
│   ├── 02_tabel_perbandingan_model.csv        # Perbandingan GCV, MSE, R² (S1, S2, S3, Parametrik)
│   ├── 03_estimator_skenario1_k3.csv          # Estimator beta & nuhat Skenario 1 (K = 3)
│   ├── 04_estimator_skenario2_k3.csv          # Estimator beta & nuhat Skenario 2 (K = 3)
│   ├── 05_estimator_skenario3_k2.csv          # Estimator beta & nuhat Skenario 3 (K = 2)
│   ├── 06_prediksi_yhat_38_wilayah.csv        # Nilai aktual vs prediksi Y1 & Y2 (38 Kab/Kota)
│   └── 07_hasil_parametrik_birespon.csv       # Koefisien, SE, t-hitung, dan Wilks' Lambda
├── docs/
│   ├── Dokumentasi_Lampiran_Miss_Nissa.pdf    # Dokumentasi Lampiran 1–13 (A4, siap cetak)
│   └── Dokumentasi_Lampiran_Miss_Nissa.docx   # Dokumentasi Lampiran 1–13 (Word editable)
└── run_simulasi/
    ├── README.md                              # Panduan studi simulasi 100 replikasi
    ├── simulasi_100_replikasi.R               # Script R simulasi otomatis (n=25,50,100; cv=0,0.5,0.9; k=1,2,3)
    └── simulasi_100_replikasi.Rmd             # R Markdown simulasi (siap Knit di Posit Cloud)
```

---

## Ringkasan Hasil Pemodelan

### 1. Uji Kelayakan Birespon
- Korelasi antar respon $r(Y_1, Y_2) = -0{,}3965$
- Uji Bartlett Sphericity: $\chi^2_{\text{hitung}} = 6{,}0714 > 3{,}842$ ($\alpha = 0{,}05$) $\implies$ variabel respon **dependen** (layak dimodelkan dengan Regresi Birespon).

### 2. Perbandingan Tiga Skenario Semiparametrik Fourier vs Parametrik Birespon

| Model | Komponen Parametrik ($x$) | Komponen Fourier ($t$) | $K$ Optimal | GCV | MSE | $R^2$ $Y_1$ (Kemiskinan) | $R^2$ $Y_2$ (Gini) |
| :--- | :--- | :--- | :-: | :-: | :-: | :-: | :-: |
| **Skenario 1** ($p=2, r=1$) | RLS, TPT | PDRB per Kapita | 3 | 3,1547 | 2,0995 | 75,63% | 15,45% |
| **Skenario 2** ($p=1, r=2$) | TPT | RLS, PDRB per Kapita | 3 | 3,4087 | **1,8507** | **78,52%** | **19,99%** |
| **Skenario 3** ($p=1, r=2$) | RLS | TPT, PDRB per Kapita | **2** | **3,0867** | 1,9238 | 77,67% | 18,52% |
| **Parametrik Birespon** | RLS, TPT, PDRB | — | — | — | 2,7997 | 67,51% | 15,26% |

- Berdasarkan **GCV minimum**: **Skenario 3 ($K = 2$)** memberikan GCV terkecil (`3,0867`).
- Berdasarkan **MSE terkecil & $R^2$ terbesar**: **Skenario 2 ($K = 3$)** menghasilkan MSE terkecil (`1,8507`) dengan $R^2$ Kemiskinan `78,52%` dan $R^2$ Gini `19,99%`.
- Seluruh model Semiparametrik Birespon Deret Fourier memiliki kinerja lebih baik dibandingkan Regresi Parametrik Birespon (`MSE = 2,7997`).

---

## Cara Menjalankan di Posit Cloud (RStudio Cloud)

1. Buka [Posit Cloud](https://posit.cloud) → klik **New Project** → **New Project from Git Repository**.
2. Masukkan URL repositori GitHub ini → tunggu hingga project selesai dimuat.
3. Jalankan salah satu file berikut:
   - **Sekali klik:** buka `src/Miss_Nissa_source_code.R` → klik **Source** (atau ketik `source("src/Miss_Nissa_source_code.R")` di Console).
   - **Per sel (mirip Colab):** buka `src/Miss_Nissa_source_code.Rmd` → klik **Run → Run All**.
4. Seluruh file hasil `.csv` akan otomatis diperbarui di folder `output_csv/`.

---

## Dokumentasi Online

- **Google Docs (Lampiran 1–13):** [Dokumentasi Lampiran Program & Output — Penelitian Miss Nissa](https://docs.google.com/document/d/14HdDflj3lWdlsLp1IfJHf_dOtcxWQnb28Xmxb_2Jl7A/edit)
- **PDF & Word Lokal:** tersedia di folder `docs/`.
