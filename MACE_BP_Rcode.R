
#######################################################
#         demo: part1 MACE-BP association             #
#######################################################
rm(list = ls())
suppressPackageStartupMessages({
  library(tidyverse)
  library(ANCOMBC)
  library(future)
  library(future.apply)
  library(openxlsx)
  library(data.table)
  library(mediation)
  library(RNOmni)
  library(openxlsx)
  library(dplyr)
  library(stringr)
  library(broom)
})
# ---------------------------------------------------------------------
# 1. 读取数据
# ---------------------------------------------------------------------
dat.pathf <- "D:/科研/舒艳铃/MACEs_PBP/R1/code/"
epi.part1 <- read.xlsx(paste0(dat.pathf,'PART1_data.xlsx'))

names(epi.part1)
nam.ace <- names(epi.part1)[grepl('mace',names(epi.part1))]
nam.acetypes <- c("mace.score","mace.score.cater5",            
                  "abuse.cat2", "famdfun.cat2", "neglect.cat2",                 
                 "violence.cat2")
nam.cov <- c("age.student","sex.student",
             "household.ecnomic.cat2","edu.mother.cat2",
             "smoke_parents")
nam.yyy <- c("conner.behavior.problems.cat2")


data <- epi.part1

# ---------- 0. 分类变量转因子（请按实际数据类型调整） ----------
# 未转因子的多分类变量会被当作连续变量处理，务必确认
cat_vars <- c("sex.student", "household.ecnomic.cat2",
              "edu.mother.cat2", "smoke_parents",
              "abuse.cat2", "famdfun.cat2", "neglect.cat2",
              "violence.cat2", "mace.score.cater5",paste0('mace.',1:13))

for (v in cat_vars) {
  if (v %in% names(data)) data[[v]] <- as.factor(data[[v]])
}
for (y in nam.yyy) {
  if (y %in% names(data)) data[[y]] <- as.factor(data[[y]])
}

# ---------- 1. 单个回归函数 ----------
run_one <- function(data, y, x, covs) {
  fml <- as.formula(paste0(y, " ~ ", x, " + ", paste(covs, collapse = " + ")))
  fit <- glm(fml, data = data, family = binomial())
  td  <- tidy(fit, exponentiate = TRUE, conf.int = TRUE)
  
  # 仅保留暴露变量对应的行
  if (is.factor(data[[x]])) {
    td <- td[str_starts(td$term, fixed(x)), ]   # 分类变量：x + level
  } else {
    td <- td[td$term == x, ]                    # 连续/二分类数值变量
  }
  
  td$outcome  <- y
  td$exposure <- x
  td
}

# ---------- 2. 批量回归 ----------
batch_logit <- function(data, outcomes, exposures, covs) {
  out <- list()
  for (y in outcomes) {
    for (x in exposures) {
      key <- paste(y, x, sep = "|")
      out[[key]] <- tryCatch(
        run_one(data, y, x, covs),
        error = function(e) {
          message("Error: ", y, " ~ ", x, " : ", e$message)
          NULL
        }
      )
    }
  }
  bind_rows(out)
}

# ---------- 3. 整理 OR / CI ----------
format_res <- function(res) {
  res %>%
    dplyr::mutate(
      OR      = round(estimate, 2),
      CI_low  = round(conf.low, 2),
      CI_high = round(conf.high, 2),
      OR_95CI = sprintf("%.2f (%.2f-%.2f)", OR, CI_low, CI_high)
    ) %>%
    dplyr::select(outcome, exposure, term,
           OR, CI_low, CI_high, OR_95CI,
           p.value) #%>%
    # dplyr::arrange(outcome, exposure, term)
}

# ---------- 4. 运行 ----------
# 方案 A：同时分析 nam.ace 与 nam.acetypes
exposures_use <- unique(c(nam.ace, nam.acetypes))

# 方案 B：分别运行（推荐，便于区分）
# res_ace    <- batch_logit(data, nam.yyy, nam.ace,     nam.cov)
# res_types  <- batch_logit(data, nam.yyy, nam.acetypes, nam.cov)
# res <- bind_rows(res_ace, res_types)

res <- batch_logit(data, nam.yyy, exposures_use, nam.cov)
res_out <- format_res(res)
print(res_out)




#######################################################
#       demo: part2 GMS-metabolites score             #
#######################################################
rm(list = ls())
suppressPackageStartupMessages({
  library(tidyverse)
  library(ANCOMBC)
  library(future)
  library(future.apply)
  library(openxlsx)
  library(data.table)
  library(mediation)
  library(RNOmni)
  library(openxlsx)
  library(dplyr)
  library(stringr)
  library(broom)
})
# ---------------------------------------------------------------------
# 1. 读取数据
# ---------------------------------------------------------------------
dat.pathf <- "D:/科研/舒艳铃/MACEs_PBP/R1/code/"
otu_counts <- read.xlsx('D:/科研/舒艳铃/MACEs_PBP/R1/code/alldata.xlsx',sheet = 1)
rownames(otu_counts) <- otu_counts$Variable
otu_counts$Variable <- NULL
clr_mat <- read.xlsx('D:/科研/舒艳铃/MACEs_PBP/R1/code/alldata.xlsx',sheet = 2)
rownames(clr_mat) <- clr_mat$species
clr_mat$species <- NULL
met <- read.xlsx('D:/科研/舒艳铃/MACEs_PBP/R1/code/alldata.xlsx',sheet = 3)
rownames(met) <- met$Variable
met$Variable <- NULL
epi <- read.xlsx('D:/科研/舒艳铃/MACEs_PBP/R1/code/alldata.xlsx',sheet = 4)
rownames(epi) <- epi$X1
epi$X1 <- NULL
samp <- rownames(epi)
## 1.6 变量
X_VAR <- "mace.score"   # 暴露（当前："mace.score"（连续）
#mace.score.cater2, abuse.cat2, neglect.cat2, famdfun.cat2, violence.cat2
X <- as.numeric(epi[[X_VAR]])
Y <- as.numeric(epi$conner.behavior.problems.cat2)

cov <- data.frame(
  edu.mother.cat2        = factor(epi$edu.mother.cat2),
  age.student            = as.numeric(epi$age.student),
  sex.student                 = factor(epi$sex.student),
  household.ecnomic.cat2 = factor(epi$household.ecnomic.cat2),
  smoke_parents               = factor(epi$smoke_parents),
  row.names                   = samp
)
COVS <- names(cov)

## 1.7 预检
n <- length(X)
if (!(n == length(Y) && n == nrow(cov) && n == nrow(otu_counts) && n == nrow(met)))
  stop("样本数不一致")
if (!identical(rownames(cov), rownames(otu_counts)) ||
    !identical(rownames(cov), rownames(met)) ||
    !identical(rownames(cov), colnames(clr_mat)))
  stop("样本顺序/名字不一致")
if (anyNA(X) || anyNA(Y)) stop("X / Y 有 NA")
if (anyNA(cov)) stop("协变量里有 NA")
if (any(colSums(otu_counts) < 1000)) stop("有样本测序深度 < 1000")
X_IS_BINARY <- length(unique(X)) <= 2 && all(X %in% c(0, 1))

cat("样本数:", n, " 物种数:", ncol(otu_counts), " 代谢物数:", ncol(met), "\n")
cat("暴露变量:", X_VAR, "（", if (X_IS_BINARY) "二分" else "连续", "）\n", sep = "")
print(table(X)); print(table(Y))

dat <- list(otu = otu_counts,      # 样本 × 物种 counts（ANCOMBC2）
            otu.clr = clr_mat,     # 物种 × 样本 CLR（GMS）
            met = met, X = X, Y = Y, cov = cov)

# ---------------------------------------------------------------------
# 2. 参数
# ---------------------------------------------------------------------
SPECIES_Q  <- 0.10
USE_SS     <- TRUE
LIB_CUT    <- 10000
PRV_CUT    <- 0.10
GMS_SOURCE <- "q"         

MET_P_CUT  <- 0.05
PCOR_Q_CUT <- 0.10
SCALE_SCORE <- TRUE       

K_FOLD <- 5
K_REP  <- 10
MED_BOOT <- TRUE
MED_SIMS <- 1000
TREAT_VAL   <- 1
CONTROL_VAL <- 0

EXPORT   <- TRUE
RUN_CV   <- FALSE
RUN_PERM <- FALSE
B_PERM   <- 1000

HAS_PPCOR <- requireNamespace("ppcor", quietly = TRUE)

# ---------------------------------------------------------------------
# 3. 工具函数
# ---------------------------------------------------------------------

# 3.0 代谢物预处理：RankNorm + scale（列内，无监督）
prep_metabolites <- function(mat) {
  mat <- as.matrix(mat)
  tmp_rn <- apply(mat, 2, RankNorm) %>% as.data.frame()
  tmp_rn_z <- scale(tmp_rn) %>% as.data.frame()
  as.matrix(tmp_rn_z)
}

# 3.1 【要求 1】物种筛选：ANCOMBC2（counts），输出 q<0.1 与 q<0.1 且 passed_ss
screen_species <- function(otu_train, meta_train, fdr_cut = SPECIES_Q,
                           use_ss = USE_SS, lib_cut = LIB_CUT,
                           prv_cut = PRV_CUT, n_cl = 1) {
  x_is_binary <- length(unique(meta_train$X)) <= 2 && all(meta_train$X %in% c(0, 1))
  if (x_is_binary) meta_train$X <- factor(meta_train$X)
  
  set.seed(123)
  fit <- try(ancombc2(
    data         = t(otu_train),          # 物种 × 样本 counts
    meta_data    = meta_train,
    fix_formula  = paste(c("X", COVS), collapse = " + "),
    group        = if (x_is_binary) "X" else NULL,
    p_adj_method = "BH",
    pseudo_sens  = use_ss,
    prv_cut      = prv_cut,
    lib_cut      = lib_cut,
    struc_zero   = x_is_binary,
    neg_lb       = TRUE,
    n_cl         = n_cl,
    verbose      = FALSE
  ), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  
  res  <- fit$res
  qcol <- grep("^q_X", names(res), value = TRUE)
  if (!length(qcol)) return(NULL)
  key  <- sub("^q_", "", qcol[1])
  qv   <- res[[paste0("q_", key)]]
  lfc  <- res[[paste0("lfc_", key)]]
  ss_col <- paste0("passed_ss_", key)
  passed <- if (use_ss && ss_col %in% names(res)) res[[ss_col]] else rep(TRUE, nrow(res))
  
  tab <- data.frame(taxon = res$taxon, lfc = lfc, q = qv, passed = passed,
                    stringsAsFactors = FALSE)
  sig_q      <- tab[!is.na(tab$q) & tab$q < fdr_cut, , drop = FALSE]
  sig_q_pass <- sig_q[sig_q$passed %in% TRUE, , drop = FALSE]
  rownames(sig_q) <- rownames(sig_q_pass) <- NULL
  
  list(fit = fit, res = res, key = key,
       sig_q = sig_q, sig_q_pass = sig_q_pass,
       n_q = nrow(sig_q), n_q_pass = nrow(sig_q_pass))
}

# 3.2 GMS：输入“物种 × 样本”的 CLR；按训练折每物种均值/SD 做 z，方向求和
gms_score <- function(clr_train, clr_test, species) {
  clr_tr <- t(clr_train)                 # 样本 × 物种
  mu  <- colMeans(clr_tr)
  sdv <- apply(clr_tr, 2, sd)
  sdv[!is.finite(sdv) | sdv <= 0] <- 1
  z_tr <- sweep(sweep(clr_tr, 2, mu, "-"), 2, sdv, "/")
  
  pos <- species$taxon[!is.na(species$lfc) & species$lfc > 0]
  neg <- species$taxon[!is.na(species$lfc) & species$lfc < 0]
  pos <- intersect(pos, colnames(z_tr))
  neg <- intersect(neg, colnames(z_tr))
  
  gms_tr <- rowSums(z_tr[, pos, drop = FALSE]) - rowSums(z_tr[, neg, drop = FALSE])
  
  gms_te <- NULL
  if (!is.null(clr_test)) {
    clr_te <- t(clr_test)                # 样本 × 物种（与训练同一物种集合）
    z_te <- sweep(sweep(clr_te, 2, mu, "-"), 2, sdv, "/")
    gms_te <- rowSums(z_te[, pos, drop = FALSE]) - rowSums(z_te[, neg, drop = FALSE])
  }
  
  list(train = gms_tr, test = gms_te, pos = pos, neg = neg)
}

# 3.3 【要求 2】与 BP 有关的代谢物：RankNorm+scale 后 glm(Y ~ M + 协变量)，p<0.05
screen_metabolites_bp <- function(met_train, Y_train, cov_train, p_cut = MET_P_CUT) {
  met_train.re <- prep_metabolites(met_train)
  tab <- bind_rows(lapply(colnames(met_train), function(m) {
    dd  <- data.frame(Y = Y_train, M = met_train.re[, m], cov_train, check.names = FALSE)
    fit <- try(glm(Y ~ M + ., data = dd, family = binomial()), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
    cf <- summary(fit)$coefficients
    if (!"M" %in% rownames(cf)) return(NULL)
    b <- cf["M", 1]; se <- cf["M", 2]
    data.frame(met = m, beta = b, se = se, OR = exp(b),
               OR_lo = exp(b - 1.96 * se), OR_hi = exp(b + 1.96 * se),
               p = cf["M", 4], stringsAsFactors = FALSE)
  }))
  tab$selected <- tab$p < p_cut
  list(tab = tab, sel = tab$met[tab$selected])
}

# 3.3b 偏相关（控制协变量，ppcor）
pcor_pearson <- function(x, y, Z) {
  Z <- as.data.frame(lapply(as.data.frame(Z), as.numeric))
  d <- data.frame(x = x, y = y, Z, check.names = FALSE)
  d <- d[complete.cases(d), , drop = FALSE]
  n <- nrow(d); k <- ncol(Z)
  if (n <= k + 2) return(c(estimate = NA_real_, p.value = NA_real_, n = n))
  if (HAS_PPCOR) {
    r <- try(ppcor::pcor.test(d$x, d$y, d[, -(1:2), drop = FALSE], method = "pearson"),
             silent = TRUE)
    if (!inherits(r, "try-error"))
      return(c(estimate = r$estimate, p.value = r$p.value, n = n))
  }
  zd <- d[, -(1:2), drop = FALSE]
  rx <- resid(lm(d$x ~ ., data = zd)); ry <- resid(lm(d$y ~ ., data = zd))
  r  <- cor(rx, ry, use = "complete.obs")
  df <- n - 2 - k
  if (!is.finite(r) || abs(r) >= 1 || df <= 0)
    return(c(estimate = r, p.value = NA_real_, n = n))
  t <- r * sqrt(df / (1 - r^2))
  c(estimate = r, p.value = 2 * pt(-abs(t), df = df), n = n)
}

# 3.4 【要求 3】代谢物评分：GMS 与 BP 相关代谢物偏相关（BH q<0.1）→ 方向法评分
#     选定代谢物先 RankNorm + scale，再做偏相关和评分
build_metabolite_score <- function(gms_train, met_train, met_test, candidates,
                                   cov_train, q_cut = PCOR_Q_CUT) {
  if (!length(candidates))
    return(list(sel = character(0), dir = numeric(0), tab = data.frame()))
  
  met_tr <- prep_metabolites(met_train[, candidates, drop = FALSE])
  met_te <- prep_metabolites(met_test[,  candidates, drop = FALSE])
  
  pc <- t(vapply(candidates, function(m)
    pcor_pearson(gms_train, met_tr[, m], cov_train), numeric(3)))
  tab <- data.frame(met = candidates,
                    r_pcor = pc[, "estimate"],
                    p_pcor = pc[, "p.value"],
                    n_eff  = pc[, "n"],
                    stringsAsFactors = FALSE)
  tab$q_bh <- p.adjust(tab$p_pcor, "BH")
  sel <- tab$met[!is.na(tab$q_bh) & tab$q_bh < q_cut]
  tab$selected <- tab$met %in% sel
  dir <- sign(tab$r_pcor[match(sel, tab$met)])
  
  if (!length(sel))
    return(list(sel = sel, dir = dir, tab = tab))
  
  pos <- sel[dir > 0]; neg <- sel[dir < 0]
  s_tr <- rowSums(met_tr[, pos, drop = FALSE]) - rowSums(met_tr[, neg, drop = FALSE])
  s_te <- rowSums(met_te[, pos, drop = FALSE]) - rowSums(met_te[, neg, drop = FALSE])
  if (SCALE_SCORE) {
    mu <- mean(s_tr); sdv <- sd(s_tr)
    if (!is.finite(sdv) || sdv == 0) sdv <- 1
    s_tr <- (s_tr - mu) / sdv
    s_te <- (s_te - mu) / sdv
  }
  list(sel = sel, dir = dir, tab = tab, train = s_tr, test = s_te)
}



# 3.5 【要求 4】中介：X → 代谢物评分 → Y（mediation::mediate）
mediate_score <- function(X, Y, M, cov, boot = MED_BOOT, sims = MED_SIMS,
                          treat.value = TREAT_VAL, control.value = CONTROL_VAL) {
  out_names <- c("acme", "acme_lo", "acme_hi", "acme_p",
                 "ade", "ade_lo", "ade_hi", "ade_p",
                 "total", "total_lo", "total_hi", "total_p",
                 "prop", "prop_lo", "prop_hi", "prop_p",
                 "a", "b", "cp")
  na_out <- setNames(rep(NA_real_, length(out_names)), out_names)
  
  d <- data.frame(X = X, Y = Y, M = M, cov, check.names = FALSE)
  f_m <- as.formula(paste("M ~ X +", paste(COVS, collapse = " + ")))
  f_y <- as.formula(paste("Y ~ X + M +", paste(COVS, collapse = " + ")))
  # do.call 内联公式/数据：mediate 的 bootstrap 会在别的环境重算 call
  m <- try(do.call(lm,  list(formula = f_m, data = d)), silent = TRUE)
  y <- try(do.call(glm, list(formula = f_y, data = d, family = binomial())), silent = TRUE)
  if (any(vapply(list(m, y), inherits, logical(1), "try-error"))) return(na_out)
  
  set.seed(1234)
  med <- try(mediation::mediate(m, y, treat = "X", mediator = "M",
                                boot = boot, sims = sims,
                                treat.value = treat.value,
                                control.value = control.value), silent = TRUE)
  if (inherits(med, "try-error")) return(na_out)
  
  c(acme   = med$d.avg,  acme_lo = med$d.avg.ci[1], acme_hi = med$d.avg.ci[2], acme_p = med$d.avg.p,
    ade    = med$z.avg,  ade_lo  = med$z.avg.ci[1], ade_hi  = med$z.avg.ci[2], ade_p  = med$z.avg.p,
    total  = med$tau.coef, total_lo = med$tau.ci[1], total_hi = med$tau.ci[2], total_p = med$tau.p,
    prop   = med$n.avg,  prop_lo = med$n.avg.ci[1], prop_hi = med$n.avg.ci[2], prop_p = med$n.avg.p,
    a = unname(coef(m)["X"]), b = unname(coef(y)["M"]), cp = unname(coef(y)["X"]))
}

# 3.6 单折流水线
run_fold <- function(dat, tr, te, detail = FALSE, n_cl_screen = 1) {
  otu_tr <- dat$otu[tr, , drop = FALSE]          # 样本 × 物种 counts
  clr_tr <- dat$otu.clr[, tr, drop = FALSE]      # 物种 × 样本 CLR
  clr_te <- dat$otu.clr[, te, drop = FALSE]
  met_tr <- dat$met[tr, , drop = FALSE]
  met_te <- dat$met[te, , drop = FALSE]
  cov_tr <- dat$cov[tr, , drop = FALSE]
  cov_te <- dat$cov[te, , drop = FALSE]
  meta_tr <- data.frame(X = dat$X[tr], cov_tr, check.names = FALSE)
  
  nil <- function(n_q = 0L, n_q_pass = 0L, n_cand = 0L, n_sel = 0L)
    list(ok = FALSE, nil = TRUE, est = NULL,
         n_q = n_q, n_q_pass = n_q_pass, n_cand = n_cand, n_sel = n_sel)
  
  ## 1) 物种筛选（counts）
  sp <- screen_species(otu_tr, meta_tr, n_cl = n_cl_screen)
  if (is.null(sp)) return(list(ok = FALSE, nil = FALSE, est = NULL,
                               n_q = NA, n_q_pass = NA, n_cand = 0, n_sel = 0))
  if (sp$n_q == 0) return(nil())
  spp <- if (identical(GMS_SOURCE, "q_pass")) sp$sig_q_pass else sp$sig_q
  if (nrow(spp) == 0) return(nil(n_q = sp$n_q))
  
  ## 2) GMS（CLR + 训练折 z 参数）
  gms <- gms_score(clr_tr, clr_te, spp)
  
  ## 3) 与 BP 相关的代谢物（RankNorm+scale 后 glm，不做 FDR）
  mb <- screen_metabolites_bp(met_tr, dat$Y[tr], cov_tr)
  if (!length(mb$sel)) return(nil(n_q = sp$n_q, n_q_pass = sp$n_q_pass))
  
  ## 4) 偏相关 → 代谢物评分
  sc <- build_metabolite_score(gms$train, met_tr, met_te, mb$sel, cov_tr)
  if (!length(sc$sel))
    return(nil(n_q = sp$n_q, n_q_pass = sp$n_q_pass, n_cand = length(mb$sel)))
  
  ## 5) 中介（留出折）
  est <- mediate_score(dat$X[te], dat$Y[te], sc$test, cov_te)
  
  list(ok = !all(is.na(est)), nil = FALSE, est = est,
       n_q = sp$n_q, n_q_pass = sp$n_q_pass,
       n_cand = length(mb$sel), n_sel = length(sc$sel),
       detail = if (detail) list(sp = sp, gms = gms, mb = mb, sc = sc,
                                 score = data.frame(ID = rownames(dat$met)[te],
                                                    gms = gms$train,
                                                    score = sc$train)) else NULL)
}

# ---------------------------------------------------------------------
# 4. 全样本（shushu 口径）跑一遍
# ---------------------------------------------------------------------
cat("\n========== 全样本（原文口径） ==========\n")
full <- run_fold(dat, seq_len(n), seq_len(n), detail = TRUE, n_cl_screen = 4)

if (isTRUE(full$ok)) {
  cat("q<0.1 物种:", full$n_q, " 其中 passed_ss==TRUE:", full$n_q_pass, "\n")
  cat("与 BP 相关代谢物（glm p<0.05，不做 FDR）:", full$n_cand, "\n")
  cat("与 GMS 偏相关（BH q<0.1）的代谢物:", full$n_sel, "\n")
  cat("\n中介结果（概率尺度）：\n")
  print(round(t(full$est), 4))
} else {
  cat("全样本流程未跑通（某一步没有特征通过筛选）\n")
}

# ---------------------------------------------------------------------
# 5. 导出全样本结果
# ---------------------------------------------------------------------
if (EXPORT && isTRUE(full$ok)) {
  sp <- full$detail$sp
  mb <- full$detail$mb
  pc <- full$detail$sc
  
  nz <- function(d) if (nrow(d)) d else tibble(note = "无记录")
  openxlsx::write.xlsx(
    list("物种_q0.1"       = nz(sp$sig_q),
         "物种_q0.1且pass" = nz(sp$sig_q_pass),
         "代谢物_glm全部"  = mb$tab,
         "代谢物_glm选中"  = mb$tab[mb$tab$selected, ],
         "代谢物_偏相关"   = pc$tab,
         "代谢物评分"      = full$detail$score,
         "中介结果"        = as.data.frame(t(full$est))),
    paste0(X_VAR,"_mediation_shushu_fixed_results.xlsx"),
    overwrite = TRUE
  )
  cat(paste0("已写出:",X_VAR,"_shushu_fixed_results.xlsx\n"))
}



# ---------------------------------------------------------------------
# 7. 全流程置换（全样本，不做 K 折：每次置换后在完整数据上重跑整条流程）
#    置换 X 后，多数情况下整条流程选不出任何特征（q<0.1 无物种），
#    此时 ACME 无定义。因此同时给两个口径：
#      p_perm  ：只用“置换后仍选出特征”的置换（分母 = 有效置换数 + 1）
#      p_perm0 ：选不出特征的置换按 ACME = 0 计入（分母 = B + 1）
# ---------------------------------------------------------------------
if (RUN_PERM && isTRUE(full$ok)) {
  cat("\n========== 全流程置换（全样本，B =", B_PERM, "）==========\n")
  t_perm <- Sys.time()
  plan(multisession, workers = max(1, parallel::detectCores() - 2))
  
  perm <- future_lapply(seq_len(B_PERM), function(b) {
    dat_p <- dat
    dat_p$X <- sample(dat$X)                       # 只置换暴露，其余保持配对
    x <- run_fold(dat_p, seq_len(n), seq_len(n))   # 完整数据跑整条流程（不做 K 折）
    if (isTRUE(x$ok)) unname(x$est["acme"]) else NA_real_
  }, future.seed = TRUE,
  future.packages = c("ANCOMBC", "ppcor", "caret", "mediation", "RNOmni", "dplyr"))
  
  perm <- unlist(perm, use.names = FALSE)
  cat("置换耗时（分钟）：",
      round(as.numeric(difftime(Sys.time(), t_perm, units = "mins")), 1), "\n")
  
  acme_obs <- unname(full$est["acme"])
  n_valid  <- sum(!is.na(perm))
  n_nil    <- sum(is.na(perm))
  
  # 主口径：只用“置换后整条流程仍能选出特征”的置换来比较
  p_perm <- (1 + sum(abs(perm) >= abs(acme_obs), na.rm = TRUE)) / (n_valid + 1)
  # 备选口径：没有特征通过 = 不存在中介路径，间接效应记 0
  perm0   <- ifelse(is.na(perm), 0, perm)
  p_perm0 <- (1 + sum(abs(perm0) >= abs(acme_obs))) / (length(perm0) + 1)
  
  cat("观测 ACME：", round(acme_obs, 4), "\n")
  cat("置换 p（仅用有效置换，分母 =", n_valid + 1, "）：", p_perm, "\n")
  cat("置换 p（无特征通过按 0 计，分母 =", length(perm0) + 1, "）：", p_perm0, "\n")
  cat("置换中无特征通过：", n_nil, "/", length(perm), "\n")
  print(quantile(perm, c(.5, .95), na.rm = TRUE))
}






library(lavaan)
X <- dat$X
Y <- dat$Y
covv <- dat$cov
GMS <- full$detail$score

dt.me.gms <- data.frame(X=X,Y=Y,covv)
dt.me.gms$ID <- rownames(dt.me.gms)
dt.me.gms <- merge(dt.me.gms,GMS,by='ID',all.x = TRUE)
epi.re <- epi
epi.re$ID <- rownames(epi)
dt.me.gms <- merge(dt.me.gms,epi.re[,c('ID','parenting.style.cat3')],by='ID',all.x = TRUE)
colnames(dt.me.gms)
# dt.me.gms$parenting.style.cat3 <- as.numeric(dt.me.gms$parenting.style.cat3)
dt <- dt.me.gms
dt$parenting01 <- as.numeric(dt$parenting.style.cat3%in%'民主型')

model_parallel <- '
  # a 路径
  score      ~ a1 * X + edu.mother.cat2 + age.student + sex.student + household.ecnomic.cat2 + smoke_parents
  parenting01 ~ a2 * X + edu.mother.cat2 + age.student + sex.student + household.ecnomic.cat2 + smoke_parents

  # 中介残差相关
  score ~~ parenting01

  # b 路径 + 直接效应
  Y ~ b1 * score + b2 * parenting01 + cprime * X +
      edu.mother.cat2 + age.student + sex.student + household.ecnomic.cat2 + smoke_parents

  # 间接效应
  indirect_score     := a1 * b1
  indirect_parenting := a2 * b2
  total_indirect     := indirect_score + indirect_parenting
  total_effect       := cprime + total_indirect
  prop_mediated      := total_indirect / total_effect
'

fit <- sem(model_parallel, data = dt, se = "bootstrap", bootstrap = 2000, missing = "fiml")
summary(fit, ci = TRUE, standardized = TRUE)





model_chain <- '
  # ---- a 路径 ----
  gms   ~ a1 * X + edu.mother.cat2 + age.student + sex.student +
                 household.ecnomic.cat2 + smoke_parents

  score ~ a2 * X + d * gms + edu.mother.cat2 + age.student +
                 sex.student + household.ecnomic.cat2 + smoke_parents

  # ---- b 路径 + 直接效应 ----
  Y ~ b1 * gms + b2 * score + cprime * X +
      edu.mother.cat2 + age.student + sex.student +
      household.ecnomic.cat2 + smoke_parents

  # ---- 间接效应 ----
  ind_gms   := a1 * b1                 # X -> gms -> Y
  ind_score := a2 * b2                 # X -> score -> Y（不经过 gms）
  ind_chain := a1 * d * b2             # X -> gms -> score -> Y
  total_indirect := ind_gms + ind_score + ind_chain
  total_effect   := cprime + total_indirect
  prop_mediated  := total_indirect / total_effect
  indprop_mediated  := ind_chain / total_effect
'

fit2 <- sem(model_chain,
            data = dt,
            se = "bootstrap",
            bootstrap = 2000,
            missing = "listwise")

summary(fit2, ci = TRUE, standardized = TRUE)




