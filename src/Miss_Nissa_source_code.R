# =====================================================================
# Penelitian Miss Nissa — Regresi Semiparametrik Birespon Deret Fourier
# Konversi 1-to-1 persis dari Miss_Nissa_source_code.ipynb
# =====================================================================

# ---------------------------------------------------------------------
# ## 0. Persiapan & Data
# Letakkan `Dataset_Miss_Nissa_Jatim.xlsx` satu folder dengan notebook ini (di Google Colab)
# ---------------------------------------------------------------------

if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
library(readxl)
library(MASS)   # ginv()

file_data <- if (file.exists("data/Dataset_Miss_Nissa_Jatim.xlsx")) {
  "data/Dataset_Miss_Nissa_Jatim.xlsx"
} else if (file.exists("../data/Dataset_Miss_Nissa_Jatim.xlsx")) {
  "../data/Dataset_Miss_Nissa_Jatim.xlsx"
} else if (file.exists("Dataset_Miss_Nissa_Jatim.xlsx")) {
  "Dataset_Miss_Nissa_Jatim.xlsx"
} else {
  found <- list.files(".", pattern = "^Dataset_Miss_Nissa_Jatim\\.xlsx$", recursive = TRUE, full.names = TRUE)
  if (length(found) > 0) found[1] else stop("File Dataset_Miss_Nissa_Jatim.xlsx tidak ditemukan!")
}

data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
cat("Ukuran data:", nrow(data), "baris x", ncol(data), "kolom\n")
data

# Statistik deskriptif seluruh variabel respon dan prediktor
summary(data[, -(1:2)])

# ---------------------------------------------------------------------
# ## Skenario 1 — Program GCV Regresi Semiparametrik Birespon Deret Fourier untuk *p*=2, *r*=1
# ---------------------------------------------------------------------

# Data (Skenario 1: p = 2, r = 1)
data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
y1 = as.matrix(data[, 3])   # Y1 : Persentase Kemiskinan (%)
y2 = as.matrix(data[, 4])   # Y2 : Gini Ratio
x1 = as.matrix(data[, 5])   # x1 : RLS
x2 = as.matrix(data[, 6])   # x2 : TPT
t1 = as.matrix(data[, 7])   # t1 : PDRB per Kapita
t  = cbind(t1)
y  = rbind(y1, y2)
p  = 2
r  = 1
n  = 38

fourier_gcv_s1 = function(y1, y2, x1, x2, t1, p, k, n, r = 1)
{
  t = cbind(t1)
  y = rbind(y1, y2)
  N <- length(y1)
  X <- matrix(1, N, p + 1)
  X[, 2:(p + 1)] <- cbind(x1, x2)
  X2 = matrix(0, n, p + 1)
  X1 = cbind(X, X2)
  X2 = cbind(X2, X)
  X  = rbind(X1, X2)

  #==================================================#
  bb = r * (k + 1)
  T1 = matrix(0, n, bb)
  for (i in 1:r)
  {
    kol = (i - 1) * (k + 1) + 1
    T1[, kol] = t[, i]
    for (j in 1:k)
    {
      T1[, kol + j] = cos(j * t[, i])
    }
  }

  T2 = matrix(0, n, bb)
  T3 = rbind(T1, T2)
  T4 = rbind(T2, T1)
  T  = cbind(T3, T4)

  #==================================================#
  v1 = as.numeric(var(y1))
  v2 = as.numeric(var(y2))
  cv = as.numeric(cov(y1, y2))
  detS = v1 * v2 - cv^2

  S1 = matrix(0, n, n)
  S2 = matrix(0, n, n)
  S3 = matrix(0, n, n)
  S4 = matrix(0, n, n)

  for (i in 1:n)
  {
    S1[i, i] =  v2 / detS
    S2[i, i] =  v1 / detS
    S3[i, i] = -cv / detS
    S4[i, i] = -cv / detS
  }

  S11 = cbind(S1, S3)
  S22 = cbind(S4, S2)

  library(MASS)
  W = rbind(S11, S22)

  #==================================================#
  I1 = diag(1, 2 * (p + 1))

  M = solve(I1 -
    (solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X))

  Ak = M %*% (solve(t(X) %*% W %*% X)) %*% (t(X) -
    t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T)) %*% W

  beta = Ak %*% y

  I2 = diag(1, 2 * bb)

  N = solve(I2 -
    (solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T))

  Bk = N %*% (solve(t(T) %*% W %*% T)) %*% (t(T) -
    t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X)) %*% W

  nuhat = Bk %*% y

  Ck = X %*% Ak + T %*% Bk

  yhat = X %*% beta + T %*% nuhat

  yhat = Ck %*% y
  #==================================================#
  I = diag(1, 2 * n)
  MSE = as.numeric((1 / (2 * n)) * t(y) %*% t(I - Ck) %*% (I - Ck) %*% y)

  GCV = MSE / ((1 / (2 * n)) * sum(diag(I - Ck)))^2
  print(GCV)
  invisible(GCV)
}

# ---------------------------------------------------------------------
# ## Skenario 1 — Program Estimasi Regresi Semiparametrik Birespon Deret Fourier untuk *p*=2, *r*=1
# ---------------------------------------------------------------------

fourier_est_s1 = function(y1, y2, x1, x2, t1, p, k, n, r = 1)
{
  t = cbind(t1)
  y = rbind(y1, y2)
  N <- length(y1)
  X <- matrix(1, N, p + 1)
  X[, 2:(p + 1)] <- cbind(x1, x2)
  X2 = matrix(0, n, p + 1)
  X1 = cbind(X, X2)
  X2 = cbind(X2, X)
  X  = rbind(X1, X2)

  #==================================================#
  bb = r * (k + 1)
  T1 = matrix(0, n, bb)
  for (i in 1:r)
  {
    kol = (i - 1) * (k + 1) + 1
    T1[, kol] = t[, i]
    for (j in 1:k)
    {
      T1[, kol + j] = cos(j * t[, i])
    }
  }

  T2 = matrix(0, n, bb)
  T3 = rbind(T1, T2)
  T4 = rbind(T2, T1)
  T  = cbind(T3, T4)

  #==================================================#
  v1 = as.numeric(var(y1))
  v2 = as.numeric(var(y2))
  cv = as.numeric(cov(y1, y2))
  detS = v1 * v2 - cv^2

  S1 = matrix(0, n, n)
  S2 = matrix(0, n, n)
  S3 = matrix(0, n, n)
  S4 = matrix(0, n, n)

  for (i in 1:n)
  {
    S1[i, i] =  v2 / detS
    S2[i, i] =  v1 / detS
    S3[i, i] = -cv / detS
    S4[i, i] = -cv / detS
  }

  S11 = cbind(S1, S3)
  S22 = cbind(S4, S2)

  library(MASS)
  W = rbind(S11, S22)

  #==================================================#
  I1 = diag(1, 2 * (p + 1))

  M = solve(I1 -
    (solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X))

  Ak = M %*% (solve(t(X) %*% W %*% X)) %*% (t(X) -
    t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T)) %*% W

  beta = Ak %*% y

  I2 = diag(1, 2 * bb)

  N = solve(I2 -
    (solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T))

  Bk = N %*% (solve(t(T) %*% W %*% T)) %*% (t(T) -
    t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X)) %*% W

  nuhat = Bk %*% y

  Ck = X %*% Ak + T %*% Bk

  yhat = X %*% beta + T %*% nuhat

  yhat = Ck %*% y
  #==================================================#
  I = diag(1, 2 * n)
  MSE = as.numeric((1 / (2 * n)) * t(y) %*% t(I - Ck) %*% (I - Ck) %*% y)

  GCV = MSE / ((1 / (2 * n)) * sum(diag(I - Ck)))^2
  Rsq = sum((yhat - mean(y))^2) / sum((y - mean(y))^2)
  y1hat = as.numeric(yhat[1:n])
  y2hat = as.numeric(yhat[(n + 1):(2 * n)])
  R2_Y1 = 1 - sum((y1 - y1hat)^2) / sum((y1 - mean(y1))^2)
  R2_Y2 = 1 - sum((y2 - y2hat)^2) / sum((y2 - mean(y2))^2)

  cat("GCV   = ", GCV, "\n")
  cat("MSE   = ", MSE, "\n")
  cat("Rsq   = ", Rsq, "\n")
  cat("R2 Y1 = ", R2_Y1, " | R2 Y2 = ", R2_Y2, "\n")
  cat("beta", "\n")
  print(beta)
  cat("nuhat", "\n")
  print(nuhat)
  cat("yhat", "\n")
  print(yhat)
  invisible(list(GCV = GCV, MSE = MSE, Rsq = Rsq, R2_Y1 = R2_Y1, R2_Y2 = R2_Y2,
                 beta = beta, nuhat = nuhat, yhat = yhat))
}

# ---------------------------------------------------------------------
# ## Skenario 2 — Program GCV Regresi Semiparametrik Birespon Deret Fourier untuk *p*=1, *r*=2
# ---------------------------------------------------------------------

# Data (Skenario 2: p = 1, r = 2)
data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
y1 = as.matrix(data[, 3])   # Y1 : Persentase Kemiskinan (%)
y2 = as.matrix(data[, 4])   # Y2 : Gini Ratio
x1 = as.matrix(data[, 6])   # x1 : TPT
t1 = as.matrix(data[, 5])   # t1 : RLS
t2 = as.matrix(data[, 7])   # t2 : PDRB per Kapita
t  = cbind(t1, t2)
y  = rbind(y1, y2)
p  = 1
r  = 2
n  = 38

fourier_gcv_s2 = function(y1, y2, x1, t1, t2, p, k, n, r = 2)
{
  t = cbind(t1, t2)
  y = rbind(y1, y2)
  N <- length(y1)
  X <- matrix(1, N, p + 1)
  X[, 2:(p + 1)] <- cbind(x1)
  X2 = matrix(0, n, p + 1)
  X1 = cbind(X, X2)
  X2 = cbind(X2, X)
  X  = rbind(X1, X2)

  #==================================================#
  bb = r * (k + 1)
  T1 = matrix(0, n, bb)
  for (i in 1:r)
  {
    kol = (i - 1) * (k + 1) + 1
    T1[, kol] = t[, i]
    for (j in 1:k)
    {
      T1[, kol + j] = cos(j * t[, i])
    }
  }

  T2 = matrix(0, n, bb)
  T3 = rbind(T1, T2)
  T4 = rbind(T2, T1)
  T  = cbind(T3, T4)

  #==================================================#
  v1 = as.numeric(var(y1))
  v2 = as.numeric(var(y2))
  cv = as.numeric(cov(y1, y2))
  detS = v1 * v2 - cv^2

  S1 = matrix(0, n, n)
  S2 = matrix(0, n, n)
  S3 = matrix(0, n, n)
  S4 = matrix(0, n, n)

  for (i in 1:n)
  {
    S1[i, i] =  v2 / detS
    S2[i, i] =  v1 / detS
    S3[i, i] = -cv / detS
    S4[i, i] = -cv / detS
  }

  S11 = cbind(S1, S3)
  S22 = cbind(S4, S2)

  library(MASS)
  W = rbind(S11, S22)

  #==================================================#
  I1 = diag(1, 2 * (p + 1))

  M = solve(I1 -
    (solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X))

  Ak = M %*% (solve(t(X) %*% W %*% X)) %*% (t(X) -
    t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T)) %*% W

  beta = Ak %*% y

  I2 = diag(1, 2 * bb)

  N = solve(I2 -
    (solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T))

  Bk = N %*% (solve(t(T) %*% W %*% T)) %*% (t(T) -
    t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X)) %*% W

  nuhat = Bk %*% y

  Ck = X %*% Ak + T %*% Bk

  yhat = X %*% beta + T %*% nuhat

  yhat = Ck %*% y
  #==================================================#
  I = diag(1, 2 * n)
  MSE = as.numeric((1 / (2 * n)) * t(y) %*% t(I - Ck) %*% (I - Ck) %*% y)

  GCV = MSE / ((1 / (2 * n)) * sum(diag(I - Ck)))^2
  print(GCV)
  invisible(GCV)
}

# ---------------------------------------------------------------------
# ## Skenario 2 — Program Estimasi Regresi Semiparametrik Birespon Deret Fourier untuk *p*=1, *r*=2
# ---------------------------------------------------------------------

fourier_est_s2 = function(y1, y2, x1, t1, t2, p, k, n, r = 2)
{
  t = cbind(t1, t2)
  y = rbind(y1, y2)
  N <- length(y1)
  X <- matrix(1, N, p + 1)
  X[, 2:(p + 1)] <- cbind(x1)
  X2 = matrix(0, n, p + 1)
  X1 = cbind(X, X2)
  X2 = cbind(X2, X)
  X  = rbind(X1, X2)

  #==================================================#
  bb = r * (k + 1)
  T1 = matrix(0, n, bb)
  for (i in 1:r)
  {
    kol = (i - 1) * (k + 1) + 1
    T1[, kol] = t[, i]
    for (j in 1:k)
    {
      T1[, kol + j] = cos(j * t[, i])
    }
  }

  T2 = matrix(0, n, bb)
  T3 = rbind(T1, T2)
  T4 = rbind(T2, T1)
  T  = cbind(T3, T4)

  #==================================================#
  v1 = as.numeric(var(y1))
  v2 = as.numeric(var(y2))
  cv = as.numeric(cov(y1, y2))
  detS = v1 * v2 - cv^2

  S1 = matrix(0, n, n)
  S2 = matrix(0, n, n)
  S3 = matrix(0, n, n)
  S4 = matrix(0, n, n)

  for (i in 1:n)
  {
    S1[i, i] =  v2 / detS
    S2[i, i] =  v1 / detS
    S3[i, i] = -cv / detS
    S4[i, i] = -cv / detS
  }

  S11 = cbind(S1, S3)
  S22 = cbind(S4, S2)

  library(MASS)
  W = rbind(S11, S22)

  #==================================================#
  I1 = diag(1, 2 * (p + 1))

  M = solve(I1 -
    (solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X))

  Ak = M %*% (solve(t(X) %*% W %*% X)) %*% (t(X) -
    t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T)) %*% W

  beta = Ak %*% y

  I2 = diag(1, 2 * bb)

  N = solve(I2 -
    (solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T))

  Bk = N %*% (solve(t(T) %*% W %*% T)) %*% (t(T) -
    t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X)) %*% W

  nuhat = Bk %*% y

  Ck = X %*% Ak + T %*% Bk

  yhat = X %*% beta + T %*% nuhat

  yhat = Ck %*% y
  #==================================================#
  I = diag(1, 2 * n)
  MSE = as.numeric((1 / (2 * n)) * t(y) %*% t(I - Ck) %*% (I - Ck) %*% y)

  GCV = MSE / ((1 / (2 * n)) * sum(diag(I - Ck)))^2
  Rsq = sum((yhat - mean(y))^2) / sum((y - mean(y))^2)
  y1hat = as.numeric(yhat[1:n])
  y2hat = as.numeric(yhat[(n + 1):(2 * n)])
  R2_Y1 = 1 - sum((y1 - y1hat)^2) / sum((y1 - mean(y1))^2)
  R2_Y2 = 1 - sum((y2 - y2hat)^2) / sum((y2 - mean(y2))^2)

  cat("GCV   = ", GCV, "\n")
  cat("MSE   = ", MSE, "\n")
  cat("Rsq   = ", Rsq, "\n")
  cat("R2 Y1 = ", R2_Y1, " | R2 Y2 = ", R2_Y2, "\n")
  cat("beta", "\n")
  print(beta)
  cat("nuhat", "\n")
  print(nuhat)
  cat("yhat", "\n")
  print(yhat)
  invisible(list(GCV = GCV, MSE = MSE, Rsq = Rsq, R2_Y1 = R2_Y1, R2_Y2 = R2_Y2,
                 beta = beta, nuhat = nuhat, yhat = yhat))
}

# ---------------------------------------------------------------------
# ## Skenario 3 — Program GCV Regresi Semiparametrik Birespon Deret Fourier untuk *p*=1, *r*=2
# ---------------------------------------------------------------------

# Data (Skenario 3: p = 1, r = 2)
data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
y1 = as.matrix(data[, 3])   # Y1 : Persentase Kemiskinan (%)
y2 = as.matrix(data[, 4])   # Y2 : Gini Ratio
x1 = as.matrix(data[, 5])   # x1 : RLS
t1 = as.matrix(data[, 6])   # t1 : TPT
t2 = as.matrix(data[, 7])   # t2 : PDRB per Kapita
t  = cbind(t1, t2)
y  = rbind(y1, y2)
p  = 1
r  = 2
n  = 38

fourier_gcv_s3 = function(y1, y2, x1, t1, t2, p, k, n, r = 2)
{
  t = cbind(t1, t2)
  y = rbind(y1, y2)
  N <- length(y1)
  X <- matrix(1, N, p + 1)
  X[, 2:(p + 1)] <- cbind(x1)
  X2 = matrix(0, n, p + 1)
  X1 = cbind(X, X2)
  X2 = cbind(X2, X)
  X  = rbind(X1, X2)

  #==================================================#
  bb = r * (k + 1)
  T1 = matrix(0, n, bb)
  for (i in 1:r)
  {
    kol = (i - 1) * (k + 1) + 1
    T1[, kol] = t[, i]
    for (j in 1:k)
    {
      T1[, kol + j] = cos(j * t[, i])
    }
  }

  T2 = matrix(0, n, bb)
  T3 = rbind(T1, T2)
  T4 = rbind(T2, T1)
  T  = cbind(T3, T4)

  #==================================================#
  v1 = as.numeric(var(y1))
  v2 = as.numeric(var(y2))
  cv = as.numeric(cov(y1, y2))
  detS = v1 * v2 - cv^2

  S1 = matrix(0, n, n)
  S2 = matrix(0, n, n)
  S3 = matrix(0, n, n)
  S4 = matrix(0, n, n)

  for (i in 1:n)
  {
    S1[i, i] =  v2 / detS
    S2[i, i] =  v1 / detS
    S3[i, i] = -cv / detS
    S4[i, i] = -cv / detS
  }

  S11 = cbind(S1, S3)
  S22 = cbind(S4, S2)

  library(MASS)
  W = rbind(S11, S22)

  #==================================================#
  I1 = diag(1, 2 * (p + 1))

  M = solve(I1 -
    (solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X))

  Ak = M %*% (solve(t(X) %*% W %*% X)) %*% (t(X) -
    t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T)) %*% W

  beta = Ak %*% y

  I2 = diag(1, 2 * bb)

  N = solve(I2 -
    (solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T))

  Bk = N %*% (solve(t(T) %*% W %*% T)) %*% (t(T) -
    t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X)) %*% W

  nuhat = Bk %*% y

  Ck = X %*% Ak + T %*% Bk

  yhat = X %*% beta + T %*% nuhat

  yhat = Ck %*% y
  #==================================================#
  I = diag(1, 2 * n)
  MSE = as.numeric((1 / (2 * n)) * t(y) %*% t(I - Ck) %*% (I - Ck) %*% y)

  GCV = MSE / ((1 / (2 * n)) * sum(diag(I - Ck)))^2
  print(GCV)
  invisible(GCV)
}

# ---------------------------------------------------------------------
# ## Skenario 3 — Program Estimasi Regresi Semiparametrik Birespon Deret Fourier untuk *p*=1, *r*=2
# ---------------------------------------------------------------------

fourier_est_s3 = function(y1, y2, x1, t1, t2, p, k, n, r = 2)
{
  t = cbind(t1, t2)
  y = rbind(y1, y2)
  N <- length(y1)
  X <- matrix(1, N, p + 1)
  X[, 2:(p + 1)] <- cbind(x1)
  X2 = matrix(0, n, p + 1)
  X1 = cbind(X, X2)
  X2 = cbind(X2, X)
  X  = rbind(X1, X2)

  #==================================================#
  bb = r * (k + 1)
  T1 = matrix(0, n, bb)
  for (i in 1:r)
  {
    kol = (i - 1) * (k + 1) + 1
    T1[, kol] = t[, i]
    for (j in 1:k)
    {
      T1[, kol + j] = cos(j * t[, i])
    }
  }

  T2 = matrix(0, n, bb)
  T3 = rbind(T1, T2)
  T4 = rbind(T2, T1)
  T  = cbind(T3, T4)

  #==================================================#
  v1 = as.numeric(var(y1))
  v2 = as.numeric(var(y2))
  cv = as.numeric(cov(y1, y2))
  detS = v1 * v2 - cv^2

  S1 = matrix(0, n, n)
  S2 = matrix(0, n, n)
  S3 = matrix(0, n, n)
  S4 = matrix(0, n, n)

  for (i in 1:n)
  {
    S1[i, i] =  v2 / detS
    S2[i, i] =  v1 / detS
    S3[i, i] = -cv / detS
    S4[i, i] = -cv / detS
  }

  S11 = cbind(S1, S3)
  S22 = cbind(S4, S2)

  library(MASS)
  W = rbind(S11, S22)

  #==================================================#
  I1 = diag(1, 2 * (p + 1))

  M = solve(I1 -
    (solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X))

  Ak = M %*% (solve(t(X) %*% W %*% X)) %*% (t(X) -
    t(X) %*% W %*% T %*% solve(t(T) %*% W %*% T) %*% t(T)) %*% W

  beta = Ak %*% y

  I2 = diag(1, 2 * bb)

  N = solve(I2 -
    (solve(t(T) %*% W %*% T) %*% t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% T))

  Bk = N %*% (solve(t(T) %*% W %*% T)) %*% (t(T) -
    t(T) %*% W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X)) %*% W

  nuhat = Bk %*% y

  Ck = X %*% Ak + T %*% Bk

  yhat = X %*% beta + T %*% nuhat

  yhat = Ck %*% y
  #==================================================#
  I = diag(1, 2 * n)
  MSE = as.numeric((1 / (2 * n)) * t(y) %*% t(I - Ck) %*% (I - Ck) %*% y)

  GCV = MSE / ((1 / (2 * n)) * sum(diag(I - Ck)))^2
  Rsq = sum((yhat - mean(y))^2) / sum((y - mean(y))^2)
  y1hat = as.numeric(yhat[1:n])
  y2hat = as.numeric(yhat[(n + 1):(2 * n)])
  R2_Y1 = 1 - sum((y1 - y1hat)^2) / sum((y1 - mean(y1))^2)
  R2_Y2 = 1 - sum((y2 - y2hat)^2) / sum((y2 - mean(y2))^2)

  cat("GCV   = ", GCV, "\n")
  cat("MSE   = ", MSE, "\n")
  cat("Rsq   = ", Rsq, "\n")
  cat("R2 Y1 = ", R2_Y1, " | R2 Y2 = ", R2_Y2, "\n")
  cat("beta", "\n")
  print(beta)
  cat("nuhat", "\n")
  print(nuhat)
  cat("yhat", "\n")
  print(yhat)
  invisible(list(GCV = GCV, MSE = MSE, Rsq = Rsq, R2_Y1 = R2_Y1, R2_Y2 = R2_Y2,
                 beta = beta, nuhat = nuhat, yhat = yhat))
}

# ---------------------------------------------------------------------
# ## Lampiran 8. Program Estimasi Regresi Parametrik Birespon
# ---------------------------------------------------------------------

#=====INPUT DATA & STATISTIK DESKRIPTIF=====
data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
Y1 = as.matrix(data[, 3]);  Y2 = as.matrix(data[, 4])
X1 = as.matrix(data[, 5]);  X2 = as.matrix(data[, 6]);  X3 = as.matrix(data[, 7])

Z = cbind(X1, X2, X3); colnames(Z) = c("X1_RLS", "X2_TPT", "X3_PDRB")
Y = cbind(Y1, Y2);     colnames(Y) = c("Y1_Kemiskinan", "Y2_Gini")
print(Y)   # figure(1) uitable
print(Z)   # figure(2) uitable

# Rata-Rata Variabel Respon dan Prediktor
miuY1 = mean(Y1); miuY2 = mean(Y2)
miuX1 = mean(X1); miuX2 = mean(X2); miuX3 = mean(X3)
print(c(miuY1 = miuY1, miuY2 = miuY2, miuX1 = miuX1, miuX2 = miuX2, miuX3 = miuX3))

# Matriks Korelasi
R = matrix(c(cor(Y1, Y1), cor(Y1, Y2),
             cor(Y2, Y1), cor(Y2, Y2)), 2, 2, byrow = TRUE)
print(R)

#=====UJI BARTLETT SPHERICITY VARIABEL RESPON (UJI KEBEBASAN)=====
n = nrow(Y); q = ncol(Y)
ChiSquare_Hit = -(n - 1 - (2 * q + 5) / 6) * log(det(R))
cat("ChiSquare_Hit =", ChiSquare_Hit, "\n")
if (ChiSquare_Hit <= 3.842) {
  cat("antar variabel respon independent\n")
} else {
  cat("antar variabel respon dependent\n")
}

#=====UJI VARIABEL RESPON BERDISTRIBUSI NORMAL MULTIVARIAT=====
# Scatter Plot  (gplotmatrix(Z, Y))
par(mfrow = c(2, 3), mar = c(4, 4, 1, 1))
for (j in 1:2) for (i in 1:3)
  plot(Z[, i], Y[, j], xlab = colnames(Z)[i], ylab = colnames(Y)[j], pch = 19, cex = 0.8)
par(mfrow = c(1, 1))

# Matriks Gabungan Array Data/Vektor Data Y1, Y2
Y = cbind(Y1, Y2)
# Matriks Varian-Covarian Y
VCy = cov(Y);       print(VCy)
# Matriks Invers Varian-Covarian Y
VCyi = solve(VCy)
# Vektor Obyek Pengamatan - Vektor Mean
Y1m = Y1 - mean(Y1)
Y2m = Y2 - mean(Y2)
m = nrow(Y1)
d_kuadrat = numeric(m)
for (i in 1:m) {
  v = c(Y1[i, 1] - miuY1, Y2[i, 1] - miuY2)
  d_kuadrat[i] = t(v) %*% VCyi %*% v
}
N = numeric(m)
for (i in 1:m) {
  if (d_kuadrat[i] < 1.386) N[i] = d_kuadrat[i]
}
print(d_kuadrat)
print(N)
# Uji Hipotesis Variabel Respon Berdistribusi Normal Multivariat
Banyaknya = 0
for (i in 1:m) {
  if (N[i] > 0) Banyaknya = Banyaknya + 1 else Banyaknya = Banyaknya
}
PersenData = (Banyaknya / n) * 100   # n = 38
cat("Banyaknya =", Banyaknya, " | PersenData =", PersenData, "%\n")
if (Banyaknya >= 0.5 * n) {
  cat("variabel respon berdistribusi normal multivariat\n")
} else {
  cat("variabel respon tidak berdistribusi normal multivariat\n")
}

#=====ANALISIS REGRESI MULTIVARIAT=====
O = matrix(1, 38, 1)  # vektor 1
X = cbind(O, X1, X2, X3)
colnames(X) = c("Konstanta", "X1_RLS", "X2_TPT", "X3_PDRB")
# ESTIMASI PARAMETER
print(t(X) %*% X)
print(solve(t(X) %*% X))
# Koefisien Regresi
Beta1 = solve(t(X) %*% X) %*% (t(X) %*% Y1)
Beta2 = solve(t(X) %*% X) %*% (t(X) %*% Y2)
Beta = cbind(Beta1, Beta2); colnames(Beta) = c("Beta1 (Y1)", "Beta2 (Y2)")  # koefisien regresi global
print(Beta)
# Residual
epsilon = Y - X %*% Beta

#=====PENGUJIAN SIGNIFIKANSI PARAMETER=====
# Tabel Multivariat Anova
I  = diag(n)
M  = X %*% solve(t(X) %*% X) %*% t(X)
X0 = X[, 1, drop = FALSE]
M0 = X0 %*% solve(t(X0) %*% X0) %*% t(X0)
tr = function(A) sum(diag(A))

SSPT = t(Y)  %*% (I - M0) %*% Y
SST1 = t(Y1) %*% (I - M0) %*% Y1   # Sum Square Terkoreksi (SST)
SST2 = t(Y2) %*% (I - M0) %*% Y2

SSPE = t(Y)  %*% (I - M) %*% Y
SSE1 = t(Y1) %*% (I - M) %*% Y1    # Sum Square Error (SSE)
SSE2 = t(Y2) %*% (I - M) %*% Y2

SSPR = SSPT - SSPE
SSR1 = SST1 - SSE1                 # Sum Square Perlakuan/Model Terkoreksi (SSP)
SSR2 = SST2 - SSE2

df_Total_Multivariat    = n - tr(M0)
df_Residual_Multivariat = n - 2 * tr(M) + tr(t(M) %*% M)
df_Model_Multivariat    = df_Total_Multivariat - df_Residual_Multivariat

MSE1 = SSE1 / df_Residual_Multivariat
MSE2 = SSE2 / df_Residual_Multivariat
MSR1 = SSR1 / df_Model_Multivariat
MSR2 = SSR2 / df_Model_Multivariat
F_Hitung1 = MSR1 / MSE1
F_Hitung2 = MSR2 / MSE2

R2_param_Y1 = as.numeric(SSR1 / SST1)
R2_param_Y2 = as.numeric(SSR2 / SST2)
MSE_param   = sum(epsilon^2) / (2 * n)

manova_tab = data.frame(
  Sumber = c("Model", "Residual", "Total"),
  df     = c(df_Model_Multivariat, df_Residual_Multivariat, df_Total_Multivariat),
  SS_Y1  = c(SSR1, SSE1, SST1), SS_Y2 = c(SSR2, SSE2, SST2),
  MS_Y1  = c(MSR1, MSE1, NA),   MS_Y2 = c(MSR2, MSE2, NA),
  F_Y1   = c(F_Hitung1, NA, NA), F_Y2 = c(F_Hitung2, NA, NA))
print(manova_tab)
cat("R2 Y1 =", R2_param_Y1, "| R2 Y2 =", R2_param_Y2, "| MSE gabungan =", MSE_param, "\n")

# Pengujian Hipotesa Serentak (Wilks' Lambda, nilai kritis otomatis utk 3 prediktor & q=2)
m_pred    = ncol(Z)
lamda     = det(t(Y) %*% Y - t(Beta) %*% t(X) %*% Y) /
            det(t(Y) %*% Y - n * colMeans(Y) %*% t(colMeans(Y)))
c_kritis  = qf(0.95, 2 * m_pred, 2 * (n - m_pred - 2)) * m_pred / (n - m_pred - 2)
lamda_tab = (1 / (1 + c_kritis))^2
cat("lamda (Wilks) =", lamda, " | lamda tabel (alpha 0.05) =", lamda_tab, "\n")
if (lamda <= lamda_tab) {
  cat("secara keseluruhan parameter tidak sama dengan nol\n")
} else {
  cat("secara keseluruhan parameter sama dengan nol\n")
}

# UJI INDIVIDU T
n = nrow(X); p_x = ncol(X)
V_beta1 = solve(t(X) %*% X) * as.numeric(SSE1 / (n - p_x))
V_beta2 = solve(t(X) %*% X) * as.numeric(SSE2 / (n - p_x))
g_kk1 = diag(V_beta1)
g_kk2 = diag(V_beta2)
SE_beta1 = sqrt(g_kk1)
SE_beta2 = sqrt(g_kk2)
SE_beta = cbind(SE_beta1, SE_beta2)
print(SE_beta)
TGLOBAL = Beta / SE_beta
print(TGLOBAL)
cat("t-tabel (alpha 0.05, df =", n - p_x, ") =", qt(0.975, n - p_x), "\n")

#=====RESIDUAL DATA=====
colnames(epsilon) = c("epsilon1", "epsilon2")
print(epsilon)
vektor_epsilon1 = epsilon[, 1]
vektor_epsilon2 = epsilon[, 2]

#=====UJI BARTLETT SPHERICITY RESIDUAL (UJI KEBEBASAN)=====
n = nrow(epsilon); q = ncol(epsilon)
R_epsilon = cor(epsilon); print(R_epsilon)
ChiSquare_Hit = -(n - 1 - (2 * q + 5) / 6) * log(det(R_epsilon))
cat("ChiSquare_Hit residual =", ChiSquare_Hit, "\n")
if (ChiSquare_Hit <= 3.842) {
  cat("residual data independent\n")
} else {
  cat("residual data tidak independent\n")
}

#=====UJI RESIDUAL BERDISTRIBUSI NORMAL MULTIVARIAT=====
miu_epsilon1 = mean(epsilon[, 1])
miu_epsilon2 = mean(epsilon[, 2])
VCepsilon  = cov(epsilon);     print(VCepsilon)
VCepsiloni = solve(VCepsilon); print(VCepsiloni)
d_square = numeric(n)
for (i in 1:n) {
  v = c(epsilon[i, 1] - miu_epsilon1, epsilon[i, 2] - miu_epsilon2)
  d_square[i] = t(v) %*% VCepsiloni %*% v
}
N_res = numeric(n)
for (i in 1:n) {
  if (d_square[i] > 1.386) N_res[i] = d_square[i]
}
print(d_square)
print(N_res)
Banyaknya = 0
for (i in 1:n) {
  if (N_res[i] > 0) Banyaknya_ = Banyaknya else Banyaknya = Banyaknya + 1
}
PersenData = (Banyaknya / n) * 100
cat("Banyaknya =", Banyaknya, " | PersenData =", PersenData, "%\n")
if (Banyaknya >= 0.5 * n) {
  cat("residual data berdistribusi normal multivariat\n")
} else {
  cat("residual data tidak berdistribusi normal multivariat\n")
}

# ---------------------------------------------------------------------
# ## Langkah Penggunaan & Output — Skenario 1 (*p*=2, *r*=1: `x` = RLS, TPT; `t` = PDRB)
# ---------------------------------------------------------------------

data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
y1 = as.matrix(data[, 3])
y2 = as.matrix(data[, 4])
x1 = as.matrix(data[, 5])   # RLS
x2 = as.matrix(data[, 6])   # TPT
t1 = as.matrix(data[, 7])   # PDRB per Kapita
t  = cbind(t1)
y  = rbind(y1, y2)
p  = 2
r  = 1
n  = 38

# Pemanggilan program Estimasi Skenario 1 pada k optimal (k = 3)
hasil_s1 = fourier_est_s1(y1, y2, x1, x2, t1, p, 3, n)

# ---------------------------------------------------------------------
# ## Langkah Penggunaan & Output — Skenario 2 (*p*=1, *r*=2: `x` = TPT; `t` = RLS, PDRB)
# ---------------------------------------------------------------------

data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
y1 = as.matrix(data[, 3])
y2 = as.matrix(data[, 4])
x1 = as.matrix(data[, 6])   # TPT
t1 = as.matrix(data[, 5])   # RLS
t2 = as.matrix(data[, 7])   # PDRB per Kapita
t  = cbind(t1, t2)
y  = rbind(y1, y2)
p  = 1
r  = 2
n  = 38

# Pemanggilan program Estimasi Skenario 2 pada k optimal (k = 3)
hasil_s2 = fourier_est_s2(y1, y2, x1, t1, t2, p, 3, n)

# ---------------------------------------------------------------------
# ## Langkah Penggunaan & Output — Skenario 3 (*p*=1, *r*=2: `x` = RLS; `t` = TPT, PDRB)
# ---------------------------------------------------------------------

data <- as.data.frame(read_excel(file_data, sheet = "Data_Penelitian"))
y1 = as.matrix(data[, 3])
y2 = as.matrix(data[, 4])
x1 = as.matrix(data[, 5])   # RLS
t1 = as.matrix(data[, 6])   # TPT
t2 = as.matrix(data[, 7])   # PDRB per Kapita
t  = cbind(t1, t2)
y  = rbind(y1, y2)
p  = 1
r  = 2
n  = 38

# Pemanggilan program Estimasi Skenario 3 pada k optimal (k = 2)
hasil_s3 = fourier_est_s3(y1, y2, x1, t1, t2, p, 2, n)

# ---------------------------------------------------------------------
# ## Ringkasan Perbandingan Ketiga Skenario vs Regresi Parametrik Birespon
# ---------------------------------------------------------------------

tabel_perbandingan = data.frame(
  Model = c(
    paste0("Skenario 1 (p=2, r=1 | x=RLS,TPT; t=PDRB | K=", 3, ")"),
    paste0("Skenario 2 (p=1, r=2 | x=TPT; t=RLS,PDRB | K=", 3, ")"),
    paste0("Skenario 3 (p=1, r=2 | x=RLS; t=TPT,PDRB | K=", 2, ")"),
    "Regresi Parametrik Birespon (3 prediktor)"
  ),
  GCV   = c(hasil_s1$GCV, hasil_s2$GCV, hasil_s3$GCV, NA),
  MSE   = c(hasil_s1$MSE, hasil_s2$MSE, hasil_s3$MSE, MSE_param),
  R2_Y1 = c(hasil_s1$R2_Y1, hasil_s2$R2_Y1, hasil_s3$R2_Y1, R2_param_Y1),
  R2_Y2 = c(hasil_s1$R2_Y2, hasil_s2$R2_Y2, hasil_s3$R2_Y2, R2_param_Y2)
)
print(tabel_perbandingan, digits = 5)

# =====================================================================
# ## Export Semua Hasil ke File CSV (folder `output_csv/`)
# =====================================================================
# Buat folder output_csv
dir.create("output_csv", showWarnings = FALSE)

# 1. Tabel GCV Osilasi k = 1, 2, 3 untuk Skenario 1, 2, 3
y1_all = as.matrix(data[, 3]); y2_all = as.matrix(data[, 4])
z1_all = as.matrix(data[, 5]); z2_all = as.matrix(data[, 6]); z3_all = as.matrix(data[, 7])

gcv_s1 = sapply(1:3, function(k) fourier_gcv_s1(y1_all, y2_all, z1_all, z2_all, z3_all, p = 2, k = k, n = 38))
gcv_s2 = sapply(1:3, function(k) fourier_gcv_s2(y1_all, y2_all, z2_all, z1_all, z3_all, p = 1, k = k, n = 38))
gcv_s3 = sapply(1:3, function(k) fourier_gcv_s3(y1_all, y2_all, z1_all, z2_all, z3_all, p = 1, k = k, n = 38))

tabel_gcv = data.frame(
  Osilasi_K = 1:3,
  GCV_Skenario1 = gcv_s1,
  GCV_Skenario2 = gcv_s2,
  GCV_Skenario3 = gcv_s3
)
write.csv(tabel_gcv, "output_csv/01_tabel_gcv_osilasi_123.csv", row.names = FALSE)

# 2. Tabel Perbandingan Model (GCV, MSE, R2_Y1, R2_Y2)
write.csv(tabel_perbandingan, "output_csv/02_tabel_perbandingan_model.csv", row.names = FALSE)

# 3. Estimator Parameter (beta & nuhat) Skenario 1, 2, 3
simpan_est = function(hasil, nama_file) {
  df = rbind(
    data.frame(Komponen = "beta",  Index = seq_len(nrow(hasil$beta)),  Nilai = as.numeric(hasil$beta)),
    data.frame(Komponen = "nuhat", Index = seq_len(nrow(hasil$nuhat)), Nilai = as.numeric(hasil$nuhat))
  )
  write.csv(df, nama_file, row.names = FALSE)
}
simpan_est(hasil_s1, "output_csv/03_estimator_skenario1_k3.csv")
simpan_est(hasil_s2, "output_csv/04_estimator_skenario2_k3.csv")
simpan_est(hasil_s3, "output_csv/05_estimator_skenario3_k2.csv")

# 4. Nilai Aktual vs Prediksi (yhat) untuk 38 Kabupaten/Kota
tabel_yhat = data.frame(
  No         = 1:38,
  Wilayah    = data[, 2],
  Y1_Aktual  = as.numeric(y1_all),
  Y1_Pred_S1 = as.numeric(hasil_s1$yhat[1:38]),
  Y1_Pred_S2 = as.numeric(hasil_s2$yhat[1:38]),
  Y1_Pred_S3 = as.numeric(hasil_s3$yhat[1:38]),
  Y2_Aktual  = as.numeric(y2_all),
  Y2_Pred_S1 = as.numeric(hasil_s1$yhat[39:76]),
  Y2_Pred_S2 = as.numeric(hasil_s2$yhat[39:76]),
  Y2_Pred_S3 = as.numeric(hasil_s3$yhat[39:76])
)
write.csv(tabel_yhat, "output_csv/06_prediksi_yhat_38_wilayah.csv", row.names = FALSE)

# 5. Hasil Regresi Parametrik Birespon (Beta, SE, t-hitung, Wilks' Lambda)
tabel_param = data.frame(
  Parameter    = rownames(Beta),
  Beta_Y1      = as.numeric(Beta[, 1]),
  SE_Y1        = as.numeric(SE_beta[, 1]),
  t_Y1         = as.numeric(TGLOBAL[, 1]),
  Beta_Y2      = as.numeric(Beta[, 2]),
  SE_Y2        = as.numeric(SE_beta[, 2]),
  t_Y2         = as.numeric(TGLOBAL[, 2]),
  Wilks_Lambda = c(lamda, rep(NA, nrow(Beta) - 1)),
  Lambda_Tabel = c(lamda_tab, rep(NA, nrow(Beta) - 1))
)
write.csv(tabel_param, "output_csv/07_hasil_parametrik_birespon.csv", row.names = FALSE)

cat("Selesai! File CSV tersimpan di output_csv/:
")
print(list.files("output_csv"))
