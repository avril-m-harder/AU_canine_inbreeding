library(pedtools)
library(ribd)
library(scales)
library(igraph)
library(ggeffects)
library(ggplot2)
library(interactions)
library(car)
library(lmtest)

dat <- read.csv('CPS_pedigree 20251204_all.csv', header = TRUE)
dat <- dat[,c('DogID','Dam.ID','Sire.ID', 'IC', 'Sex')]
colnames(dat)[1] <- 'id'
dat[dat$Sex == 'M', 'Sex'] <- 1
dat[dat$Sex == 'F', 'Sex'] <- 2

pedAll <- pedtools::ped(id = dat$id, fid = dat$Sire.ID, mid = dat$Dam.ID, sex = dat$Sex, )

## convert pedigree to igraph structure
df <- as.data.frame(pedAll)
edges <- data.frame()
father_edges <- df[df$fid != 0, c("id", "fid")]
colnames(father_edges)[2] <- 'pid'
if (nrow(father_edges) > 0) {
  edges <- rbind(edges, father_edges)
}
mother_edges <- df[df$mid != 0, c("id", "mid")]
colnames(mother_edges)[2] <- 'pid'
if (nrow(mother_edges) > 0) {
  edges <- rbind(edges, mother_edges)
}
rm(mother_edges, father_edges)
graph.ped <- graph_from_data_frame(edges, directed = FALSE, vertices = df$id)
rm(df, edges)

wide.dat <- read.table('plinkHom_and_other_metrics_summary.txt', sep = '\t', header = TRUE)
wide.dat <- wide.dat[,c('id','IC','depth','LDpruned.f.roh')]

most.gens <- generations(pedAll, what = 'depth') ## for each individual, returns longest chain up to a founder
most.gens <- most.gens[names(most.gens) %in% wide.dat$id]
most.gens <- cbind(names(most.gens), most.gens)
colnames(most.gens) <- c('id','most.gens')
wide.dat <- merge(wide.dat, most.gens, by = 'id')
plot(wide.dat$most.gens, abs(wide.dat$IC - wide.dat$LDpruned.f.roh))

wide.dat$n.anc <- NA
wide.dat$n.anc.zero <- NA
wide.dat$mean.anc.ic <- NA
wide.dat$mean.anc.ic.nonzero <- NA
wide.dat$mean.anc.path.len <-  NA
wide.dat$median.anc.path.len <-  NA
wide.dat$mean.found.path.len <- NA
wide.dat$median.found.path.len <- NA
founds <- founders(pedAll)
for(r in 1:nrow(wide.dat)){
  print(r/nrow(wide.dat))
  dog <- wide.dat$id[r]
  tmp <- ancestors(pedAll, id = dog) ## return list of all ancestors of focal dog
  wide.dat$n.anc[r] <- length(tmp)   ## save number of ancestors in pedigree
  tmp.dat <- dat[which(dat$id %in% tmp),]  ## get pedigree info for ancestors
  wide.dat$n.anc.zero[r] <- nrow(tmp.dat[which(tmp.dat$IC == 0),])  ## get number of ancestors for which Fped == 0
  wide.dat$mean.anc.ic[r] <- mean(tmp.dat$IC) ## get mean Fped for all ancestors
  wide.dat$mean.anc.ic.nonzero[r] <- mean(tmp.dat[which(tmp.dat$IC != 0), 'IC']) ## get mean Fped for ancestors with != 0 values

  ## save shortest path length between ancestor and focal dog
  NGEN <- NULL
  for(anc in tmp){
    tmp.path <- shortest_paths(graph.ped, from = as.character(dog), to = as.character(anc),
                               output = 'vpath')
    n <- length(names(tmp.path$vpath[[1]]))
    NGEN <- c(NGEN, n)
  }
  wide.dat$mean.anc.path.len[r] <-  mean(NGEN)
  wide.dat$median.anc.path.len[r] <-  median(NGEN)
  
  ## do the same but just for founders
  tmp <- tmp[tmp %in% founds]
  for(found in tmp){
    tmp.path <- shortest_paths(graph.ped, from = as.character(dog), to = as.character(found),
                               output = 'vpath')
    n <- length(names(tmp.path$vpath[[1]]))
    NGEN <- c(NGEN, n)
  }
  wide.dat$mean.found.path.len[r] <-  mean(NGEN)
  wide.dat$median.found.path.len[r] <-  median(NGEN)

  write.csv(wide.dat, 'wide_dat_w_ngen_calcs_full_ped.csv', row.names = FALSE)
}
wide.dat <- read.csv('wide_dat_w_ngen_calcs_full_ped.csv', header = TRUE)
wide.dat$prop.anc.zero <- wide.dat$n.anc.zero/wide.dat$n.anc
wide.dat$prop.anc.nonzero <- 1 - wide.dat$prop.anc.zero
wide.dat$ped.gen.discrep <- (wide.dat$LDpruned.f.roh - wide.dat$IC)/(wide.dat$LDpruned.f.roh + wide.dat$IC)

## Froh ~ Fped
pdf('model_diagnostics.pdf', width = 5, height = 13)
par(mfrow=c(5,1), mar = c(5,4,0,1))
mod <- lm(wide.dat$LDpruned.f.roh ~ wide.dat$IC)
plot(wide.dat$IC, wide.dat$LDpruned.f.roh, pch = 16, col = alpha('dodgerblue', 0.8),
     xlab = 'Fped', ylab = 'Froh')
abline(mod)
wide.dat$mod.resid <- mod$residuals
hist(wide.dat$mod.resid, main = '')

plot(wide.dat$mod.resid, wide.dat$LDpruned.f.roh, pch = 16,
     col = alpha('dodgerblue', 0.8), ylab = 'Froh', xlab = 'Model residuals')
plot(wide.dat$mod.resid, wide.dat$IC, pch = 16,
     col = alpha('dodgerblue', 0.8), ylab = 'Fped', xlab = 'Model residuals')

tmp <- wide.dat[which(wide.dat$LDpruned.f.roh >= 0.025),] ## dropping F1s
mod <- lm(tmp$LDpruned.f.roh ~ tmp$IC)
plot(tmp$IC, tmp$LDpruned.f.roh, pch = 16, col = alpha('dodgerblue', 0.8),
     xlab = 'Fped', ylab = 'Froh')
abline(mod)
tmp$mod.resid <- mod$residuals
hist(tmp$mod.resid, main = '')

plot(tmp$mod.resid, tmp$LDpruned.f.roh, pch = 16,
     col = alpha('dodgerblue', 0.8), ylab = 'Froh', xlab = 'Model residuals')
plot(tmp$mod.resid, tmp$IC, pch = 16,
     col = alpha('dodgerblue', 0.8), ylab = 'Fped', xlab = 'Model residuals')
dev.off()

##### explore relationships between residuals (biological noise around relationship) and pedigree depth measures #####
pal <- colorRampPalette(c('blue','green'))(20)
wide.dat$colour <- scales::col_numeric(
  palette = pal,
  domain = range(wide.dat$LDpruned.f.roh)
)(wide.dat$LDpruned.f.roh)

pdf('pedigree_info_metrics-x-mod_residuals.pdf', 
    width = 7, height = 5)
par(mar = c(5,5,4,6)+0.1)
resp.term <- wide.dat$mod.resid
fmt <- '(Froh ~ Fped) residuals'
clr <- 'grey70'
hist(wide.dat$mod.resid, main = '')
for(colm in c(2:4,10:18)){
  plot(wide.dat[,colm], resp.term,
       pch = 16, col = alpha(wide.dat$colour, 0.8),
       xlab = colnames(wide.dat)[colm],
       ylab = fmt)
  mod <- lm(resp.term ~ wide.dat[,colm])
  r2 <- summary(mod)$r.squared
  p <- summary(mod)$coefficients[,4][2]
  int <- coef(mod)[1]
  slp <- coef(mod)[2]
  x.min <- min(wide.dat[,colm])
  x.max <- max(wide.dat[,colm])
  y.min <- (slp * x.min) + int
  y.max <- (slp * x.max) + int
  lines(c(x.min, x.max), c(y.min, y.max), lwd = 2, col = clr)
  mtext(paste0('p = ',format(p, digits = 3),'   r2 = ',format(r2, digits = 3)), 
        at = min(wide.dat[,colm]), adj = 0, font = 3)
  par(xpd = TRUE)
  legend(
    'right', 
    legend = c('Max Froh', rep("", 18), "Min Froh"), # Labels at the top and bottom slots
    fill = rev(pal),           # Array of colors
    border = NA,                           # Removes lines between blocks
    y.intersp = 0.15,                      # Compresses vertical spacing into a strip
    bty = "n",                              # Hides the outer box frame
    inset = -0.25
  )
  par(xpd = FALSE)
}
dev.off()

##### selecting pedigree depth measures for assumption checks #####
## most.gens = greatest distance to an ancestor (generations)
## mean.anc.path.len = mean distance to ancestors (generations)
## prop.anc.zero = proportion of ancestors that are founders (F = 0)

## background grey
bg.grey <- 'grey95'
## plot gridline grey
line.grey <- 'grey80'
color <- '#785EF0'
pt.alph <- 0.6

## + check effect of excluding GWP F1s
tmp <- wide.dat[which(wide.dat$LDpruned.f.roh >= 0.025),]

## most.gens
mod <- lm(mod.resid ~ most.gens, data = wide.dat)
par(mfrow = c(2,2))
plot(mod)
resettest(mod) # NS
bptest(mod) # highly sig
shapiro.test(residuals(mod)) ## highly sig
confint(mod, parm = '(Intercept)', level = 0.95) ## includes zero
confint(mod, parm = 'most.gens', level = 0.95) ## very tight, includes zero

mod <- lm(mod.resid ~ most.gens, data = tmp)
par(mfrow = c(2,2))
plot(mod)
resettest(mod) # NS
bptest(mod) # --> now NS
shapiro.test(residuals(mod)) ## --> now NS
confint(mod, parm = '(Intercept)', level = 0.95) ## does not include zero
confint(mod, parm = 'most.gens', level = 0.95) ## very tight, does not include zero

## mean.anc.path.len
mod <- lm(mod.resid ~ mean.found.path.len, data = wide.dat)
par(mfrow = c(2,2))
plot(mod)
resettest(mod) # NS
bptest(mod) # highly sig
shapiro.test(residuals(mod)) ## --> sig
confint(mod, parm = '(Intercept)', level = 0.95) ## includes zero
confint(mod, parm = 'mean.found.path.len', level = 0.95) ## includes zero


mod <- lm(mod.resid ~ mean.found.path.len, data = tmp)
par(mfrow = c(2,2))
plot(mod)
resettest(mod) # NS
bptest(mod) # --> now NS
shapiro.test(residuals(mod)) ## --> now NS
confint(mod, parm = '(Intercept)', level = 0.95) ## does not include zero
confint(mod, parm = 'mean.found.path.len', level = 0.95) ## tight, does not include zero

wid <- 4
hit <- 3
## plot passing models
p <- ggplot(wide.dat, aes(x = most.gens, y = mod.resid)) +
  geom_hline(yintercept = 0, linetype = 'longdash', color = 'grey80', linewidth = 0.75) +
  geom_point(colour = color, alpha = pt.alph) +
  geom_smooth(method = 'lm', se = TRUE, level = 0.95, fill = color, alpha = 0.5, color = color) +
  labs(
    x = 'Greatest distance to founder (generations)',
    y = 'Model residuals') +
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
pdf('mostgens_v_residuals.pdf', width = wid, height = hit)
print(p)
dev.off()

p <- ggplot(wide.dat, aes(x = mean.anc.path.len, y = mod.resid)) +
  geom_hline(yintercept = 0, linetype = 'longdash', color = 'grey80', linewidth = 0.75) +
  geom_point(colour = color, alpha = pt.alph) +
  geom_smooth(method = 'lm', se = TRUE, level = 0.95, fill = color, alpha = 0.5, color = color) +
  labs(
    x = 'Mean distance to founders (generations)',
    y = 'Model residuals') +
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
pdf('meanfounddist_v_residuals.pdf', width = wid, height = hit)
print(p)
dev.off()

