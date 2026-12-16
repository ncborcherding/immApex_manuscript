suppressPackageStartupMessages(library(data.table))
SP <- Sys.getenv("SP"); D <- readRDS(file.path(SP,"cdr3","vjl_counts.rds"))
agg <- D$agg; meta <- D$meta
setDT(agg); setDT(meta)
# presence of each V-J combo per sample, per cohort
pres <- agg[, .(n = sum(n)), by = .(cohort, sample_id, v, j)]
ns <- meta[, .(N = .N), by = cohort]
cnt <- pres[, .(k = uniqueN(sample_id)), by = .(cohort, v, j)]
cnt <- merge(cnt, ns, by = "cohort"); cnt[, frac := k/N]
w <- dcast(cnt, v + j ~ cohort, value.var = "frac", fill = 0)
setnames(w, c("Sanders","Sigdel"), c("f_sa","f_si"))
shared <- w[f_sa >= 0.5 & f_si >= 0.5]
cat("V-J combos: Sanders-only", nrow(w[f_sa>=0.5 & f_si<0.5]),
    " Sigdel-only", nrow(w[f_si>=0.5 & f_sa<0.5]),
    " shared(>=50% both)", nrow(shared), " total seen", nrow(w), "\n")
# V genes present >=50% of samples in both
vc <- agg[, .(k = uniqueN(sample_id)), by = .(cohort, v)]
vc <- merge(vc, ns, by="cohort"); vc[, frac := k/N]
vw <- dcast(vc, v ~ cohort, value.var="frac", fill=0)
setnames(vw, c("Sanders","Sigdel"), c("f_sa","f_si"))
sharedV <- vw[f_sa >= 0.5 & f_si >= 0.5, v]
cat("V genes shared:", length(sharedV), " Sanders-only:", nrow(vw[f_sa>=.5 & f_si<.5]),
    " Sigdel-only:", nrow(vw[f_si>=.5 & f_sa<.5]), "\n")
cat("Sanders-only V:", vw[f_sa>=.5 & f_si<.5, v], "\n")
cat("Sigdel-only  V:", vw[f_si>=.5 & f_sa<.5, v], "\n")
# template coverage retained by the shared V-J restriction
key_sh <- paste(shared$v, shared$j)
agg[, keyvj := paste(v, j)]
cov <- agg[, .(tot = sum(n), kept = sum(n[keyvj %in% key_sh])), by = .(cohort, sample_id)]
cov[, frac := kept/tot]
cat("\ntemplate coverage retained by shared V-J:\n")
print(cov[, .(med = median(frac), min = min(frac), q05 = quantile(frac,.05)), by = cohort])
saveRDS(list(shared_vj = shared, sharedV = sharedV, vw = vw, cov = cov),
        file.path(SP,"cdr3","vocab.rds"))
# depth retention at candidate rarefaction depths within the shared restriction
dep <- agg[keyvj %in% key_sh, .(d = sum(n)), by = .(cohort, sample_id)]
for (dd in c(10000, 20000, 30000, 50000)) {
  cat(sprintf("depth %6d : Sanders %2d/54 kept, Sigdel %3d/189 kept\n", dd,
      nrow(dep[cohort=="Sanders" & d>=dd]), nrow(dep[cohort=="Sigdel" & d>=dd])))
}
saveRDS(dep, file.path(SP,"cdr3","depth_shared.rds"))
