`%notin%` <- Negate(`%in%`)
library(scales)
library(karyoploteR)
library(ggplot2)
library(rstatix)
library(dplyr)
library(ggpmisc)

##### Define colors for sample effort levels #####
colours <- c('LDpruned' = '#785EF0',
             'thinned100k'  = '#648FFF',
             'thinned50k' = '#DC267F',
             'thinned10k' = '#FE6100',
             'thinned5k'  = '#FFB000')
bg.grey <- 'grey95'
line.grey <- 'grey80'
len.thresh <- 100e3

##### >> Read in pedigree info to add estimators to #####
ped <- read.table('25_07_22_phenos_dogIDs.txt', sep = '\t', header = TRUE)
ped <- ped[,c('dog_ID','YOB','Cross','Pheno_toDate','Color','Dam.ID','Sire.ID')]
ics <- read.table('DCSITE_T2.2_genomes_summary_20250126_w_pedigree.n227_colsubset.txt', 
                  sep = '\t', header = TRUE)
ics <- ics[,c('dog_ID', 'IC')]
ped <- merge(ped, ics, by = 'dog_ID', all.x = TRUE)
colnames(ped)[1] <- 'id'

##### >> Read in PLINK --homozyg results + calculate fROH #####
fai <- read.table('Canis_lupus_var_CPS14009.HAP1.mainGenome.fasta.gz.fai')
tot.len <- sum(fai[c(1:38), 2])

hom.fn <- 'LDpruned_roh_100kb_0het_50kbDense_min100SNPs.hom'
set <- unlist(strsplit(hom.fn, split = '_'))[1]
hom.wide.dat <- read.table(hom.fn,
                      header = TRUE)
hom.wide.dat$len <- abs(hom.wide.dat$POS2 - hom.wide.dat$POS1) + 1
hom.wide.dat <- hom.wide.dat[hom.wide.dat$len >= len.thresh,]

## replace sample names
OUT <- NULL
for(i in unique(hom.wide.dat$FID)){
  sub <- hom.wide.dat[hom.wide.dat$FID == i,]
  n.roh <- nrow(sub)
  tot.roh <- sum(sub$len)
  f.roh <- tot.roh/tot.len
  save <- c(i, n.roh, tot.roh, f.roh)
  OUT <- rbind(OUT, save)
}
wide.dat <- as.data.frame(OUT)
colnames(wide.dat) <- c('id','n.roh','tot.roh','f.roh')
for(c in c(2:ncol(wide.dat))){
  wide.dat[,c] <- as.numeric(wide.dat[,c])
}
colnames(wide.dat)[c(2:ncol(wide.dat))] <- paste0(set,'.',colnames(wide.dat)[c(2:ncol(wide.dat))])
ped <- merge(ped, wide.dat, by = 'id', all.x = TRUE)
write.table(ped, 'plink_hom_summary.txt', sep = '\t', quote = FALSE, row.names = FALSE)

##### >> >> Read in formatted PLINK hom data #####
wide.dat <- read.table('plink_hom_summary.txt', sep = '\t', header = TRUE)

##### Read in other metrics and add to data #####
##### >> vcftools het + fHOM (from Zhang et al. 2015; Wright 1948 execess of hom) #####
fns <- list.files('vcftools_het_files/', pattern = '0.6')
labs <- c('thinned100k','thinned10k','thinned50k','thinned5k','LDpruned')
for(i in 1:length(fns)){
  tmp <- read.table(paste0('vcftools_het_files/',fns[i]), header = TRUE)
  tmp$id <- do.call(rbind, strsplit(tmp$INDV, split = '_'))[,1]
  ## replace sample names
  tmp <- merge(tmp, samps, by.x = 'id', by.y = 'vcf.id')
  tmp$id <- tmp$id.y
  tmp$prop.het <- 1-(tmp$O.HOM./tmp$N_SITES)
  tmp$fHOM <- (tmp$O.HOM. - tmp$E.HOM.)/(1 - tmp$E.HOM.)
  tmp <- tmp[,c('id','prop.het','F','fHOM')]
  n.loc <- gsub('ldprun-', '', labs[i])
  colnames(tmp)[2] <- paste0(n.loc,'.',colnames(tmp)[2])
  colnames(tmp)[3] <- paste0(n.loc,'.',colnames(tmp)[3])
  colnames(tmp)[4] <- paste0(n.loc,'.',colnames(tmp)[4])
  wide.dat <- merge(wide.dat, tmp, by = 'id')
}
fns <- list.files('vcftools_het_files/', pattern = 'autosomes')
labs <- c('full')
for(i in 1:length(fns)){
  tmp <- read.table(paste0('vcftools_het_files/',fns[i]), header = TRUE)
  tmp$id <- do.call(rbind, strsplit(tmp$INDV, split = '_'))[,1]
  tmp$prop.het <- 1-(tmp$O.HOM./tmp$N_SITES)
  tmp$fHOM <- (tmp$O.HOM. - tmp$E.HOM.)/(1 - tmp$E.HOM.)
  tmp <- tmp[,c('id','prop.het','F','fHOM')]
  n.loc <- gsub('ldprun-', '', labs[i])
  colnames(tmp)[2] <- paste0(n.loc,'.',colnames(tmp)[2])
  colnames(tmp)[3] <- paste0(n.loc,'.',colnames(tmp)[3])
  colnames(tmp)[4] <- paste0(n.loc,'.',colnames(tmp)[4])
  wide.dat <- merge(wide.dat, tmp, by = 'id')
}

##### Plots #####
##### >> Fped vs. Froh #####
tmp <- wide.dat[which(wide.dat$LDpruned.f.roh >= 0.025),]
mod1 <- lm(LDpruned.f.roh ~ IC, data = wide.dat)
mod2 <- lm(LDpruned.f.roh ~ IC, data = tmp)
confint(mod1, parm = '(Intercept)', level = 0.95)
confint(mod2, parm = '(Intercept)', level = 0.95)
confint(mod1, parm = 'IC', level = 0.95)
confint(mod2, parm = 'IC', level = 0.95)

p <- ggplot(wide.dat, aes(x = IC, y = LDpruned.f.roh)) +
  geom_point(colour = colours[names(colours) == 'LDpruned']) +
  geom_smooth(method = 'lm', se = TRUE, level = 0.95, fill = colours[names(colours) == 'LDpruned'], alpha = 0.5, color = colours[names(colours) == 'LDpruned']) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed', color = 'grey50', linewidth = 0.75) +
  labs(
    x = expression(paste('Pedigree inbreeding estimate (',italic('F')[ped],')')),
    y = expression(paste('Genomic inbreeding estimate (',italic('F')[ROH],')'))) +
  theme(
    panel.background = element_rect(fill = bg.grey),
    plot.background = element_blank(),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, linewidth = 0.25),
    panel.grid.minor = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = rel(1.9)),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = rel(2))
  )

pdf(paste0('pedIC_v_fROH-LDpruned.pdf'), width = 7, height = 5)
print(p)
dev.off()

##### >> Fped vs. Froh w/ annotated thresholds #####
mod <- lm(LDpruned.f.roh ~ IC, dat = wide.dat)
confint(mod, 'IC', level = 0.95) ## includes 1
int <- coef(mod)[1]
slope <- coef(mod)[2]
new.x.1 <- 0.1
new.x.2 <- 0.03
new.y.1 <- (slope * new.x.1) + int
new.y.2 <- (slope * new.x.2) + int

high.thresh.col <- 'grey20'
low.thresh.col <- 'grey40'
thresh.wid <- 0.5
pt.alph <- 0.6

p <- ggplot(wide.dat, aes(x = IC, y = LDpruned.f.roh)) +
  annotate('segment', x = new.x.1, xend = new.x.1, y = -1, yend = new.y.1,
           colour = high.thresh.col, linewidth = thresh.wid, linetype = 'dashed') +
  annotate('segment', x = -1, xend = new.x.1, y = new.y.1, yend = new.y.1,
           colour = high.thresh.col, linewidth = thresh.wid, linetype = 'dashed') +
  annotate('segment', x = new.x.2, xend = new.x.2, y = -1, yend = new.y.2,
           colour = low.thresh.col, linewidth = thresh.wid, linetype = 'dashed') +
  annotate('segment', x = -1, xend = new.x.2, y = new.y.2, yend = new.y.2,
           colour = low.thresh.col, linewidth = thresh.wid, linetype = 'dashed') +
  geom_point(colour = colours[names(colours) == 'LDpruned'], alpha = pt.alph) +
  geom_smooth(method = 'lm', se = TRUE, level = 0.95, fill = colours[names(colours) == 'LDpruned'], alpha = 0.5, color = colours[names(colours) == 'LDpruned']) +
  geom_abline(intercept = 0, slope = 1, linetype = 'longdash', color = 'grey80', linewidth = 0.75) +
  labs(
    x = expression(paste('Pedigree inbreeding estimate (',italic('F')[ped],')')),
    y = expression(paste('Genomic inbreeding estimate (',italic('F')[ROH],')'))) +
  coord_cartesian(xlim = c(min(wide.dat$IC), max(wide.dat$IC)), ylim = c(min(wide.dat$LDpruned.f.roh), max(wide.dat$LDpruned.f.roh))) +
  theme(
    panel.background = element_rect(fill = bg.grey),
    plot.background = element_blank(),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, linewidth = 0.25),
    panel.grid.minor = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = rel(1.9)),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = rel(2))
  )
pdf(paste0('pedIC_v_fROH-LDpruned.pdf'), width = 7, height = 5)
print(p)
dev.off()
  
##### >> Plot litter-level Froh values #####
tmp <- wide.dat
tmp <- tmp[!is.na(tmp$Dam.ID),]
tmp <- tmp[!is.na(tmp$Sire.ID),]
tmp$litter.id <- paste0(tmp$Dam.ID,'.',tmp$Sire.ID,'.',tmp$YOB)
tmp <- subset(tmp, duplicated(litter.id) | duplicated(litter.id, fromLast = TRUE))
tmp$litter.id <- as.factor(tmp$litter.id)

grad <- colorRampPalette(colors = colours)
litter.colors <- grad(length(unique(tmp$litter.id)))

pdf('pedIC_v_fROH-LDpruned-litters.pdf', width = 8, height = 5)
p <- ggplot(tmp, aes(x = IC, y = LDpruned.f.roh, color = litter.id)) +
  geom_point(shape = 1) +
  geom_line(aes(group = litter.id)) +
  scale_color_manual(values = litter.colors) +
  labs(
    x = expression(paste('Pedigree inbreeding estimate (',italic('F')[ped],')')),
    y = expression(paste('Genomic inbreeding estimate (',italic('F')[ROH],')'))) +
  theme(
    panel.background = element_rect(fill = bg.grey),
    plot.background = element_rect(fill = 'transparent', color = NA),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, linewidth = 0.25),
    panel.grid.minor = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = rel(1.9)),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = rel(2)),
    legend.position = 'none'
  )
print(p)
dev.off()

##### >> LDpruned prop.het vs. LDpruned Froh #####
p <- ggplot(wide.dat, aes(x = LDpruned.prop.het, y = LDpruned.f.roh)) +
  scale_x_continuous(breaks = c(0.3, 0.35, 0.4)) +
  scale_y_continuous(breaks = c(0, 0.1 ,0.2)) +
  geom_smooth(method = "lm", se = TRUE, level = 0.95, 
              color = colours[names(colours) == 'LDpruned']) +
  geom_point(alpha = 0.6, color = colours[names(colours) == 'LDpruned']) +
  labs(
    x = expression('Full SNP set heterozygosity'), 
    y = expression(paste('Full SNP set ',italic('F')[ROH]))) +
  theme(
    panel.background = element_rect(fill = bg.grey),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = 12),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.position = 'right', ## or none
    panel.grid.minor = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25)
  ) +
  stat_poly_eq(
    aes(label = after_stat(rr.label)),
    method = "lm",
    formula = y ~ x,
    parse = TRUE,
    size = 5,
    color = colours[names(colours) == 'LDpruned'],
    inherit.aes = TRUE,
    geom = 'label_npc',
    label.x = 'right',
    label.y = 'top',
    fill = bg.grey,
    label.size = 0,
    vstep = 0.06
  )

pdf('LDprophet_v_LDfROH.pdf',
    width = 5, height = 5.5)
print(p)
dev.off()

##### >> LDpruned prop.het vs. LDpruned Froh + 5k prop.het vs. LDpruned Froh #####
tmp1 <- long.dat[long.dat$set == 'LDpruned',]
tmp2 <- long.dat[long.dat$set == 'thinned5k',]
all(tmp1$id == tmp2$id)
tmp2$f.roh <- tmp1$f.roh
tmp <- rbind(tmp1, tmp2)
colnames(tmp)[12] <- 'LDpruned.f.froh'
tmp$set <- factor(tmp$set, levels = c('LDpruned','thinned5k'))
rm(tmp1, tmp2)
tmp.colours <- colours[names(colours) %in% levels(tmp$set)]

p <- ggplot(tmp, aes(x = prop.het, y = LDpruned.f.froh, colour = set, fill = set)) +
  scale_x_continuous(breaks = c(0.3, 0.35, 0.4)) +
  scale_y_continuous(breaks = c(0, 0.1 ,0.2)) +
  geom_point(alpha = 0.6, show.legend = TRUE) +
  geom_smooth(method = "lm", se = TRUE, level = 0.95) +
  labs(
    x = expression('Full SNP set heterozygosity'), 
    y = expression(paste('Full SNP set ',italic('F')[ROH]))) +
  theme(
    panel.background = element_rect(fill = bg.grey),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = 12),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.position = 'right', ## or none
    panel.grid.minor = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25)
  ) +
  scale_color_manual(values = tmp.colours) +
  scale_fill_manual(values = tmp.colours) +
  stat_poly_eq(
    aes(label = after_stat(rr.label)),
    method = "lm",
    formula = y ~ x,
    parse = TRUE,
    size = 5,
    inherit.aes = TRUE,
    geom = 'label_npc',
    label.x = 'right',
    label.y = 'top',
    fill = bg.grey,
    label.size = 0,
    vstep = 0.06
  )
pdf('LDprophet_v_LDfROH-plus5kthinned.pdf',
    width = 6.5, height = 5.5)
print(p)
dev.off()

##### >> LDpruned prop het vs. thinned prop hets #####
tmp1 <- long.dat[which(!is.na(long.dat$prop.het) & long.dat$set != 'LDpruned'),]
tmp2 <- long.dat[which(long.dat$set == 'LDpruned'), c('id','prop.het')]
colnames(tmp2)[2] <- 'LDpruned.prop.het'
tmp <- merge(tmp1, tmp2, by = 'id', all.x = TRUE)
tmp$set <- factor(tmp$set, levels = c('thinned100k','thinned50k','thinned10k','thinned5k'))
rm(tmp1, tmp2)
tmp.colours <- colours[names(colours) %in% levels(tmp$set)]

## get model values
for(set in unique(tmp$set)){
  print(set)
  sub <- tmp[which(tmp$set == set),]
  mod <- lm(LDpruned.prop.het ~ prop.het, data = sub)
  print(summary(mod))
  print(confint(mod, parm = '(Intercept)', level = 0.95))
  print(confint(mod, parm = 'prop.het', level = 0.95))
}

## calculate het corresponding to FROH threshold of 0.14
sub <- long.dat[which(long.dat$set == 'LDpruned'), c('id','prop.het', 'f.roh')]
mod <- lm(prop.het ~ f.roh, dat = sub)
int <- coef(mod)[1]
slope <- coef(mod)[2]
new.x.1 <- 0.14
new.y.1 <- (slope * new.x.1) + int
new.y.1

p <- ggplot(data = tmp, aes(x = LDpruned.prop.het, y = prop.het, colour = set, fill = set)) +
  scale_x_continuous(breaks = c(0.3, 0.35, 0.4)) +
  scale_y_continuous(breaks = c(0.3, 0.35, 0.4)) +
  geom_point(alpha = 0.6, show.legend = TRUE) +
  geom_smooth(method = "lm", se = TRUE, level = 0.95) +
  geom_abline(intercept = 0, slope = 1, color = "grey40", linetype = "dashed") +
  # coord_equal() +
  labs(
    y = expression('Thinned SNP sets heterozygosity'), 
    x = expression('Full SNP set heterozygosity'),
    color = 'SNP set', fill = 'SNP set') +
  theme(
    panel.background = element_rect(fill = bg.grey),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = 12),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.position = 'right', ## or none
    # panel.grid.minor = element_blank()
    panel.grid.minor = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25)
  ) +
  scale_color_manual(values = tmp.colours) +
  scale_fill_manual(values = tmp.colours) +
  stat_poly_eq(
    aes(label = after_stat(rr.label)),
    method = "lm",
    formula = y ~ x,
    parse = TRUE,
    size = 5,
    inherit.aes = TRUE,
    geom = 'label_npc',
    label.x = 'left',
    label.y = 'top',
    fill = bg.grey,
    label.size = 0,
    vstep = 0.06
  )
pdf('LDprophet_v_thinnedprophet.pdf',
    width = 6.5, height = 5.5)
print(p)
dev.off()

##### >> LDpruned prop het vs. thinned prop hets - 1 panel per level #####
tmp1 <- long.dat[which(!is.na(long.dat$prop.het) & long.dat$set != 'LDpruned'),]
tmp2 <- long.dat[which(long.dat$set == 'LDpruned'), c('id','prop.het')]
colnames(tmp2)[2] <- 'LDpruned.prop.het'
tmp <- merge(tmp1, tmp2, by = 'id', all.x = TRUE)
tmp$set <- factor(tmp$set, levels = c('thinned100k','thinned50k','thinned10k','thinned5k'))
rm(tmp1, tmp2)
tmp.colours <- colours[names(colours) %in% levels(tmp$set)]

p <- ggplot(data = tmp, aes(y = LDpruned.prop.het, x = prop.het, colour = set, fill = set)) +
  scale_x_continuous(breaks = c(0.3, 0.35, 0.4)) +
  scale_y_continuous(breaks = c(0.3, 0.35, 0.4)) +
  geom_abline(intercept = 0, slope = 1, color = "grey40", linetype = "dashed") +
  geom_point(alpha = 0.6, show.legend = TRUE) +
  geom_smooth(method = "lm", se = TRUE, level = 0.95) +
  # coord_equal() +
  facet_wrap(~ set, nrow = 2) +
  labs(
    x = expression('Thinned SNP sets heterozygosity'), 
    y = expression('Full SNP set heterozygosity'),
    color = 'SNP set', fill = 'SNP set') +
  theme(
    panel.background = element_rect(fill = bg.grey),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = 12),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.position = 'right', ## or none
    # panel.grid.minor = element_blank()
    panel.grid.minor = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25)
  ) +
  scale_color_manual(values = tmp.colours) +
  scale_fill_manual(values = tmp.colours) +
  stat_poly_eq(
    aes(label = after_stat(rr.label)),
    method = "lm",
    formula = y ~ x,
    parse = TRUE,
    size = 5,
    inherit.aes = TRUE,
    geom = 'label_npc',
    label.x = 'left',
    label.y = 'top',
    fill = bg.grey,
    label.size = 0,
    vstep = 0
  )
pdf('LDprophet_v_thinnedprophet-panel_per_level.pdf',
    width = 6.5, height = 5.5)
print(p)
dev.off()
  
##### >> thinned prop hets vs. full fROH - 1 panel per level #####
tmp1 <- long.dat[which(!is.na(long.dat$prop.het) & long.dat$set != 'LDpruned'),]
tmp2 <- long.dat[which(long.dat$set == 'LDpruned'), c('id','f.roh')]
colnames(tmp2)[2] <- 'LDpruned.f.roh'
tmp <- merge(tmp1, tmp2, by = 'id', all.x = TRUE)
tmp$set <- factor(tmp$set, levels = c('thinned100k','thinned50k','thinned10k','thinned5k'))
rm(tmp1, tmp2)
tmp.colours <- colours[names(colours) %in% levels(tmp$set)]

p <- ggplot(data = tmp, aes(x = prop.het, y = LDpruned.f.roh, colour = set, fill = set)) +
  scale_x_continuous(breaks = c(0.3, 0.35, 0.4)) +
  geom_abline(intercept = 0, slope = 1, color = "grey40", linetype = "dashed") +
  geom_point(alpha = 0.6, show.legend = TRUE) +
  geom_smooth(method = "lm", se = TRUE, level = 0.95) +
  facet_wrap(~ set, nrow = 2) +
  labs(
    x = expression('Thinned SNP sets heterozygosity'), 
    y = expression('Full SNP set fROH'),
    color = 'SNP set', fill = 'SNP set') +
  theme(
    panel.background = element_rect(fill = bg.grey),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = 12),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.position = 'right', ## or none
    panel.grid.minor = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25)
  ) +
  scale_color_manual(values = tmp.colours) +
  scale_fill_manual(values = tmp.colours) +
  stat_poly_eq(
    aes(label = after_stat(rr.label)),
    method = "lm",
    formula = y ~ x,
    parse = TRUE,
    size = 5,
    inherit.aes = TRUE,
    geom = 'label_npc',
    label.x = 'left',
    label.y = 'top',
    fill = bg.grey,
    label.size = 0,
    vstep = 0
  )
pdf('LDprophet_v_thinnedprophet-panel_per_level.pdf',
    width = 6.5, height = 5.5)
print(p)
dev.off()

##### >> LDpruned Froh vs. all prop hets #####
tmp1 <- long.dat[which(!is.na(long.dat$prop.het)),]
tmp2 <- long.dat[which(long.dat$set == 'LDpruned'), c('id','f.roh')]
colnames(tmp2)[2] <- 'LDpruned.f.roh'
tmp <- merge(tmp1, tmp2, by = 'id', all.x = TRUE)
tmp$set <- factor(tmp$set, levels = c('LDpruned','thinned100k','thinned50k','thinned10k','thinned5k'))
rm(tmp1, tmp2)
tmp.colours <- colours[names(colours) %in% levels(tmp$set)]

## get model values
for(set in unique(tmp$set)){
  print(set)
  sub <- tmp[which(tmp$set == set),]
  mod <- lm(LDpruned.f.roh ~ prop.het, data = sub)
  print(summary(mod))
  print(confint(mod, parm = '(Intercept)', level = 0.95))
  print(confint(mod, parm = 'prop.het', level = 0.95))
}
p <- ggplot(data = tmp, aes(x = LDpruned.f.roh, y = prop.het, colour = set, fill = set)) +
  scale_x_continuous(breaks = c(0, 0.1, 0.2)) +
  scale_y_continuous(breaks = c(0.3, 0.35, 0.4)) +
  geom_point(alpha = 0.6, show.legend = TRUE) +
  geom_smooth(method = "lm", se = TRUE, level = 0.95) +
  # coord_equal() +
  labs(
    y = expression('Thinned SNP sets heterozygosity'), 
    x = expression(paste('Full SNP set ',italic('F')[ROH])), 
    color = 'SNP set', fill = 'SNP set') +
  theme(
    panel.background = element_rect(fill = bg.grey),
    panel.grid.major = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25),
    axis.ticks = element_blank(),
    axis.text = element_text(color = 'black', size = 12),
    axis.line = element_line(colour = 'black', linewidth = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10)),
    text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.position = 'right', ## or none
    # panel.grid.minor = element_blank()
    panel.grid.minor = element_line(linetype = 'dashed', color = line.grey, 
                                    linewidth = 0.25)
  ) +
  scale_color_manual(values = tmp.colours) +
  scale_fill_manual(values = tmp.colours) +
  stat_poly_eq(
    aes(label = after_stat(rr.label)),
    method = "lm",
    formula = y ~ x,
    parse = TRUE,
    size = 5,
    inherit.aes = TRUE,
    geom = 'label_npc',
    label.x = 'right',
    label.y = 'top',
    fill = bg.grey,
    label.size = 0,
    vstep = 0.06
  )
pdf('LDfROH_v_allprophet.pdf',
    width = 7, height = 5.5)
print(p)
dev.off()