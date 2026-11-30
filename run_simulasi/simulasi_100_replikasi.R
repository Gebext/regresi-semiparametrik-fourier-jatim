# =====================================================================
# Studi Simulasi 100 Replikasi
# Regresi Semiparametrik Birespon dengan Pendekatan Deret Fourier
# Spesifikasi:
#   - Ukuran sampel : n = 25, 50, 100
#   - Variabel      : Y1, Y2 (respon), x1 (parametrik, p=1), z1 (Fourier, r=1)
#   - Prediktor     : x1 ~ Uniform(0, 2), z1 ~ Uniform(0, 2)
#   - Error         : (e1, e2) ~ Normal Bivariat(0, Sigma), v1 = 1, v2 = 1
#   - Korelasi (cv) : 0, 0.5, 0.9
#   - Osilasi (s/k) : 1, 2, 3
#   - Replikasi     : 100 kali otomatis (set.seed = 123)
# =====================================================================

if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(MASS)     # mvrnorm()
library(writexl)  # write_xlsx()

# ---------------------------------------------------------------------
# 1. Fungsi Estimasi Regresi Semiparametrik Birespon Deret Fourier (p=1, r=1)
# ---------------------------------------------------------------------
fourier_sim_p1r1 = function(y1, y2, x1, z1, k, W)
{
  n = length(y1)
  p = 1
  r = 1
  y = rbind(as.matrix(y1), as.matrix(y2))

  # Matriks Desain Parametrik X (intersep + x1) -> blok diagonal 2n x 4
  X0 = cbind(1, x1)
  X2 = matrix(0, n, p + 1)
  X1 = cbind(X0, X2)
  X2 = cbind(X2, X0)
  X  = rbind(X1, X2)

  # Matriks Basis Nonparametrik Deret Fourier T -> blok diagonal 2n x 2(k+1)
  bb = r * (k + 1)
  T1 = matrix(0, n, bb)
  T1[, 1] = z1
  for (j in 1:k)
  {
    T1[, 1 + j] = cos(j * z1)
  }
  T2 = matrix(0, n, bb)
  T3 = rbind(T1, T2)
  T4 = rbind(T2, T1)
  T  = cbind(T3, T4)

  # Estimasi Parameter WLS (M, Ak, beta, N, Bk, nuhat)
  I1      = diag(1, 2 * (p + 1))
  XtW     = t(X) %*% W
  TtW     = t(T) %*% W
  invXtWX = solve(XtW %*% X)
  invTtWT = solve(TtW %*% T)

  M     = solve(I1 - (invXtWX %*% XtW %*% T %*% invTtWT %*% TtW %*% X))
  Ak    = M %*% invXtWX %*% (t(X) - XtW %*% T %*% invTtWT %*% t(T)) %*% W
  beta  = Ak %*% y

  I2    = diag(1, 2 * bb)
  N     = solve(I2 - (invTtWT %*% TtW %*% X %*% invXtWX %*% XtW %*% T))
  Bk    = N %*% invTtWT %*% (t(T) - TtW %*% X %*% invXtWX %*% t(X)) %*% W
  nuhat = Bk %*% y

  # Hat Matrix Ck, Prediksi yhat, MSE, GCV, dan R2
  Ck    = X %*% Ak + T %*% Bk
  yhat  = Ck %*% y
  res   = as.numeric(y - yhat)
  MSE   = mean(res^2)
  trIC  = 2 * n - sum(diag(Ck))
  GCV   = MSE / ((1 / (2 * n)) * trIC)^2

  y1hat = as.numeric(yhat[1:n])
  y2hat = as.numeric(yhat[(n + 1):(2 * n)])
  R2_Y1 = 1 - sum((y1 - y1hat)^2) / sum((y1 - mean(y1))^2)
  R2_Y2 = 1 - sum((y2 - y2hat)^2) / sum((y2 - mean(y2))^2)

  list(
    GCV   = GCV,
    MSE   = MSE,
    R2_Y1 = R2_Y1,
    R2_Y2 = R2_Y2,
    beta  = as.numeric(beta),
    nuhat = as.numeric(nuhat)
  )
}

# ---------------------------------------------------------------------
# 2. Parameter Simulasi
# ---------------------------------------------------------------------
n_list  = c(25, 50, 100)
cv_list = c(0, 0.5, 0.9)
k_list  = 1:3
R_rep   = 100

detail_list = list()
idx_row     = 1

t_mulai = proc.time()
set.seed(123)

for (n in n_list)
{
  for (cv in cv_list)
  {
    # Matriks Varian-Kovarians Sigma dan Matriks Pembobot W = Sigma^-1 kron I_n
    v1   = 1
    v2   = 1
    detS = v1 * v2 - cv^2

    S1 = diag( v2 / detS, n)
    S2 = diag( v1 / detS, n)
    S3 = diag(-cv / detS, n)
    S4 = diag(-cv / detS, n)
    W  = rbind(cbind(S1, S3), cbind(S4, S2))

    Sigma = matrix(c(v1, cv, cv, v2), 2, 2)

    # Loop 100 replikasi otomatis
    for (rep_i in 1:R_rep)
    {
      x1  = runif(n, 0, 2)
      z1  = runif(n, 0, 2)
      err = mvrnorm(n, mu = c(0, 0), Sigma = Sigma)

      # Fungsi pembangkitan data respon Y1 dan Y2
      y1 =  0.0413 + 0.326 * x1 - 1.50 * z1 -       cos(6 * pi * z1) + err[, 1]
      y2 = -1.0150 + 0.939 * x1 - 1.75 * z1 - 1.2 * cos(6 * pi * z1) + err[, 2]

      for (k in k_list)
      {
        out = fourier_sim_p1r1(y1, y2, x1, z1, k = k, W = W)

        detail_list[[idx_row]] = data.frame(
          n         = n,
          Korelasi  = cv,
          Osilasi   = k,
          Replikasi = rep_i,
          GCV       = out$GCV,
          MSE       = out$MSE,
          R2_Y1     = out$R2_Y1,
          R2_Y2     = out$R2_Y2,
          b0_Y1     = out$beta[1],
          b1_Y1     = out$beta[2],
          b0_Y2     = out$beta[3],
          b1_Y2     = out$beta[4]
        )
        idx_row = idx_row + 1
      }
    }
    cat(sprintf("Selesai: n = %3d | cv = %.1f (%d replikasi)\n", n, cv, R_rep))
  }
}

durasi = (proc.time() - t_mulai)[["elapsed"]]
cat(sprintf("\nTotal waktu eksekusi: %.2f detik\n", durasi))

df_detail = do.call(rbind, detail_list)

# ---------------------------------------------------------------------
# 3. Agregasi Rata-rata (Mean) dan Standar Deviasi (SD) dari 100 Replikasi
# ---------------------------------------------------------------------
df_mean = aggregate(
  cbind(GCV, MSE, R2_Y1, R2_Y2, b0_Y1, b1_Y1, b0_Y2, b1_Y2) ~ n + Korelasi + Osilasi,
  data = df_detail, FUN = mean
)
df_sd = aggregate(
  cbind(GCV, MSE, R2_Y1, R2_Y2) ~ n + Korelasi + Osilasi,
  data = df_detail, FUN = sd
)
colnames(df_sd)[4:7] = c("SD_GCV", "SD_MSE", "SD_R2_Y1", "SD_R2_Y2")

df_ringkasan = merge(df_mean, df_sd, by = c("n", "Korelasi", "Osilasi"))
df_ringkasan = df_ringkasan[order(df_ringkasan$n, df_ringkasan$Korelasi, df_ringkasan$Osilasi), ]
rownames(df_ringkasan) = NULL

# ---------------------------------------------------------------------
# 4. Susun Tabel Menyamping (Korelasi, Osilasi, n = 25, n = 50, n = 100)
# ---------------------------------------------------------------------
buat_tabel_menyamping = function(df, kolom_nilai)
{
  grid = expand.grid(Osilasi = k_list, Korelasi = cv_list)
  grid = grid[, c("Korelasi", "Osilasi")]
  for (n_val in n_list)
  {
    sub_df = df[df$n == n_val, ]
    vals = mapply(function(r_v, k_v) {
      sub_df[sub_df$Korelasi == r_v & sub_df$Osilasi == k_v, kolom_nilai]
    }, grid$Korelasi, grid$Osilasi)
    grid[[paste0("n = ", n_val)]] = as.numeric(vals)
  }
  grid
}

tabel_gcv   = buat_tabel_menyamping(df_mean, "GCV")
tabel_mse   = buat_tabel_menyamping(df_mean, "MSE")
tabel_r2_y1 = buat_tabel_menyamping(df_mean, "R2_Y1")
tabel_r2_y2 = buat_tabel_menyamping(df_mean, "R2_Y2")

cat("\n=====================================================================\n")
cat("TABEL RATA-RATA GCV (100 Replikasi | v1 = 1, v2 = 1)\n")
cat("=====================================================================\n")
print(tabel_gcv, row.names = FALSE, digits = 5)

cat("\n=====================================================================\n")
cat("TABEL RATA-RATA MSE (100 Replikasi | v1 = 1, v2 = 1)\n")
cat("=====================================================================\n")
print(tabel_mse, row.names = FALSE, digits = 5)

# ---------------------------------------------------------------------
# 5. Export Output ke Folder output_simulasi/ (Excel 1 File + CSV)
# ---------------------------------------------------------------------
out_dir = "output_simulasi"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

write_xlsx(
  list(
    Tabel_GCV            = tabel_gcv,
    Tabel_MSE            = tabel_mse,
    Tabel_R2_Y1          = tabel_r2_y1,
    Tabel_R2_Y2          = tabel_r2_y2,
    Ringkasan_Mean_SD    = df_ringkasan,
    Detail_100_Replikasi = df_detail
  ),
  path = file.path(out_dir, "Hasil_Simulasi_100_Replikasi.xlsx")
)

write.csv(tabel_gcv,    file.path(out_dir, "01_tabel_gcv_100rep.csv"),       row.names = FALSE)
write.csv(tabel_mse,    file.path(out_dir, "02_tabel_mse_100rep.csv"),       row.names = FALSE)
write.csv(df_ringkasan, file.path(out_dir, "03_ringkasan_mean_sd_100rep.csv"), row.names = FALSE)
write.csv(df_detail,    file.path(out_dir, "04_detail_100_replikasi.csv"),   row.names = FALSE)

cat("\nSelesai! Semua output tersimpan di folder", out_dir, ":\n")
print(list.files(out_dir))
