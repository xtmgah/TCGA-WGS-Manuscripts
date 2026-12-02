# Statistics used by the current figures. Inputs were verified by the Python entrypoint.
args <- commandArgs(trailingOnly=TRUE)
paths <- read.delim(args[1], stringsAsFactors=FALSE)
read_input <- function(name) read.delim(gzfile(paths$file[match(name, paths$id)]), check.names=FALSE)
out <- args[2]
write_result <- function(x, name) write.table(x, file.path(out,paste0(name,'.tsv')), sep='\t', quote=FALSE,row.names=FALSE)
checks <- list()
compare <- function(name, actual, expected, tolerance=1e-7) {
  if (!length(actual) || length(actual)!=length(expected) || any(!is.finite(actual)) || any(!is.finite(expected))) stop(name, ': invalid comparison')
  difference <- max(abs(actual-expected))
  if (difference>tolerance) stop(name, ': maximum absolute difference ',difference)
  checks[[name]] <<- data.frame(check=name, entries=length(actual), max_difference=difference)
}
library(survival)
for (cohort in c('ASTRO','GBM')) {
  levels <- if(cohort=='ASTRO') c('17p-Amp','CIC/TERT') else c('C19','C19/20','TWR')
  km <- read_input(paste0(cohort,'_km'))
  km$group <- factor(km$group,levels=levels)
  fit <- survfit(Surv(os_time,os_event)~group,data=km)
  curve <- summary(fit,censored=TRUE)
  write_result(data.frame(group=sub('^group=','',curve$strata), time=curve$time, survival=curve$surv,
                          lower=curve$lower,upper=curve$upper,censored=curve$n.censor),paste0(cohort,'_curve'))
  logrank <- survdiff(Surv(os_time,os_event)~group,data=km)
  p <- pchisq(logrank$chisq,length(levels)-1,lower.tail=FALSE)
  reference <- read_input(paste0(cohort,'_all_KM_tests'))
  compare(paste(cohort,'KM'),c(nrow(km),sum(km$os_event),p), c(reference$n,reference$events,reference$p_value))
  d <- read_input(paste0(cohort,'_model'))
  d$group <- factor(d$group,levels=levels)
  formula <- Surv(os_time,os_event)~group+purity10+PC1_z+PC2_z+age10+sex
  if(cohort=='ASTRO') formula <- update(formula,.~.+grade)
  f <- summary(coxph(formula,data=d,ties='efron'))
  result <- data.frame(term=rownames(f$coef),estimate=f$conf.int[,1],lo=f$conf.int[,3],hi=f$conf.int[,4],p=f$coef[,5])
  expected <- read_input(paste0(cohort,'_all_cox_terms'))
  ref <- expected[match(result$term,expected$term),]
  compare(paste(cohort,'Cox HR and CI'),unlist(result[,2:5]),unlist(ref[,c('estimate','conf.low','conf.high','p.value')]))
  write_result(result,paste0(cohort,'_cox'))
}
d <- read_input('dosage')
dose_fit <- lm(mutant_copies_raw ~ I(total_cn_raw-2)*Evo_Group,data=d)
compare('TP53 dosage coefficients',coef(dose_fit),read_input('dosage_fit')$estimate,1e-6)
write_result(data.frame(estimate=coef(dose_fit)),'tp53_fit')
metrics <- read_input('astro_values')
tests <- read_input('tests29')
scores <- function(v) split(metrics[[v]], metrics$Evo_Group)
tests$p <- vapply(seq_len(nrow(tests)),function(i){
  g <- lapply(scores(tests$variable[i]),na.omit)
  if(tests$test_family[i]=='binary_fisher'){
    g <- lapply(g,function(x) if(is.character(x)) as.integer(as.logical(x)) else as.numeric(x))
    tab <- rbind(vapply(g,sum,numeric(1)), lengths(g)-vapply(g,sum,numeric(1)))
    return(fisher.test(tab)$p.value)
  }
  wilcox.test(g[[1]],g[[2]],exact=FALSE)$p.value
},numeric(1))
compare('ASTRO 29 nominal tests',tests$p,tests$pvalue)
tests$q <- p.adjust(tests$p,'BH')
compare('ASTRO 29 BH family',tests$q,tests$q_BH_29)
write_result(tests,'astro_tests')
ef <- read_input('effects')
for(i in seq_len(nrow(ef))){
  g <- lapply(scores(ef$variable[i]),na.omit)
  if(ef$value_transform[i]=='log10p1') g <- lapply(g,function(x)log10(x+1))
  pooled <- sqrt(sum((lengths(g)-1)*vapply(g,var,numeric(1)))/(sum(lengths(g))-2))
  ef$effect[i] <- (mean(g[[1]])-mean(g[[2]]))/pooled
  ef$p[i] <- wilcox.test(g[[1]],g[[2]],exact=FALSE)$p.value
}
ef$q <- p.adjust(ef$p,'BH')
compare('ASTRO 12 standardized differences',ef$effect,ef$standardized_mean_difference)
compare('ASTRO 12 BH family',ef$q,ef$adjusted_pvalue)
write_result(ef,'astro_effects')
for(name in c('timing','diagnosis')){
  d <- read_input(name)
  tests <- read_input(paste0(name,'_q'))
  if(name=='diagnosis'){d$metric <- 'Diagnosis';d$value <- d$age_at_diagnosis}
  for(i in seq_len(nrow(tests))){
    t <- tests[i,]
    s <- subset(d,family==t$family & metric==t$metric)
    tests$p[i] <- wilcox.test(s$value[s$group==t$group1],s$value[s$group==t$group2],exact=FALSE)$p.value
  }
  tests$q <- ave(tests$p,tests$family,tests$metric,FUN=function(x)p.adjust(x,'BH'))
  compare(paste(name,'pairwise P'),tests$p,tests$p_value)
  compare(paste(name,'BH family'),tests$q,tests$q_BH)
  write_result(tests,paste0(name,'_comparisons'))
}
genes <- read_input('genes')
tests <- read_input('gene_tests')
for(i in seq_len(nrow(tests))){
  t <- tests[i,]
  subset <- genes[genes$gene==t$gene,]
  g <- subset$DN_Group==t$DN_Group
  a <- sum(subset$positive[g]);b <- sum(subset$positive[!g])
  tests$p[i] <- fisher.test(matrix(c(a,sum(subset$denominator[g])-a,b,sum(subset$denominator[!g])-b),2))$p.value
}
tests$q <- p.adjust(tests$p,'BH')
compare('51 recurrent ecDNA gene tests',tests$q,tests$fdr)
write_result(tests,'ecdna_tests')
states <- read_input('rna_state')
states$dominant_state <- factor(states$dominant_state)
s0 <- nnet::multinom(dominant_state~RNA_Center+BB_Purity,data=states,trace=FALSE, maxit=1000)
s1 <- nnet::multinom(dominant_state~RNA_Center+BB_Purity+DN_Group,data=states,trace=FALSE,maxit=1000)
ll0 <- logLik(s0);ll1 <- logLik(s1)
p <- pchisq(2*(as.numeric(ll1)-as.numeric(ll0)),attr(ll1,'df')-attr(ll0,'df'),lower.tail=FALSE)
compare('Dominant state adjusted log10 P',log10(p),log10(read_input('state_p')$P),.001)
write_result(data.frame(p=p),'state_test')
egfr <- read_input('egfr_q')
for(i in seq_len(nrow(egfr))){
  copy <- egfr$metric[i]=='EGFR ecDNA maximum copy number'
  d <- read_input(if(copy) 'egfr_cn' else 'egfr_rna')
  v <- d[[2]]
  egfr$p[i] <- wilcox.test(v[d$DN_Group==egfr$group_1[i]],v[d$DN_Group==egfr$group_2[i]],exact=FALSE)$p.value
}
egfr$q <- ave(egfr$p,egfr$metric,FUN=function(p)p.adjust(p,'BH'))
compare('EGFR CN and expression comparisons',egfr$q,egfr$fdr)
write_result(egfr,'egfr_tests')
# HC3 sandwich covariance using the same Gaussian models and residual df
# as the archived fits. Replace displayed P values within the full BH family.
hc3 <- function(formula, data, group_column, first, second){
  data[[group_column]] <- factor(data[[group_column]],levels=paste0('GBM-',1:3))
  model <- lm(formula,data)
  x <- model.matrix(model)
  bread <- solve(crossprod(x))
  adjusted <- residuals(model)/(1-hatvalues(model))
  covariance <- bread %*% crossprod(x*adjusted) %*% bread
  contrast <- numeric(ncol(x))
  if(first!='GBM-1') contrast[match(paste0(group_column,first),colnames(x))] <- 1
  if(second!='GBM-1') contrast[match(paste0(group_column,second),colnames(x))] <- -1
  est <- sum(coef(model)*contrast)
  se <- sqrt(drop(contrast%*%covariance%*%contrast))
  c(estimate=est,SE=se,p=2*pt(-abs(est/se),df.residual(model)))
}
d <- read_input('math')
math <- read_input('math_q')
for(i in seq_len(nrow(math))){
  pair <- strsplit(math$contrast[i],' minus ',fixed=TRUE)[[1]]
  stats <- hc3(math_score~group+BB_Purity+PGA+log2_depth,d,'group',pair[1],pair[2])
  compare(paste('MATH coefficient',i),stats[1],math$estimate[i])
  math$p[i] <- stats[3]
}
math$q <- p.adjust(math$p,'BH')
compare('MATH adjusted q',math$q,math$q_BH)
write_result(math,'math_tests')
family <- read_input('burden_family')
burden <- read_input('burden_q')
for(i in seq_len(nrow(burden))){
  t <- burden[i,]
  stats <- hc3(Response~Denovo_Group+Age10+Male+Purity+LogDepth+LogNormalDepth,
               read_input(t$Metric),'Denovo_Group',t$A,t$B)
  compare(paste(t$Metric,t$A,t$B),stats[1:2],c(t$Estimate,t$SE_HC3))
  use <- with(family,Family=='GBM_groups' & Metric==t$Metric & A==t$A & B==t$B)
  stopifnot(sum(use)==1)
  family$P[use] <- stats[3]
}
family$q <- p.adjust(family$P,'BH')
compare('Full primary burden BH family',family$q,family$BH_q)
write_result(subset(family,Family=='GBM_groups' & Metric %in% c('Subclonal','CNA')),'burden_tests')
vals <- read_input('gbm_values'); genome <- read_input('gbm_q')
for(i in seq_len(nrow(genome))){
  t <- genome[i,];d <- vals[vals$metric==t$metric,]
  genome$p[i] <- wilcox.test(d$value[d$DN_Group==t$group1],d$value[d$DN_Group==t$group2],exact=FALSE)$p.value
}
genome$q <- ave(genome$p,genome$metric,FUN=function(x)p.adjust(x,'BH'))
compare('GBM ploidy and PGA pairwise q',genome$q,genome$q_value)
write_result(genome,'genome_tests')
d <- read_input('oncogene_count')
groups <- split(d$n_distinct_oncogenes,d$DN_Group)
dens <- lapply(groups,function(x)density(x,bw=.60,from=0,to=11,n=512))
peak <- max(vapply(dens,function(x)max(x$y),numeric(1)))
ridge <- do.call(rbind,lapply(names(dens),function(g){
  r <- dens[[g]]
  data.frame(DN_Group=g,x=r$x,height=ifelse(r$y >= .002*peak, 1.34*r$y/peak,0))
}))
write_result(ridge,'ridges')
write_result(do.call(rbind,checks),'statistics_checks')
