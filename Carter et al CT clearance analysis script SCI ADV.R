### CT clearance analysis to publish
### Kayla A. Carter
### 12 / 8 / 26
### code to reproduce analyses and figures presented in the CT clearance manuscript submitted to Science Advances






##############
### set up ###
##############

library(DESeq2)
library(limma)
library(DataCombine)
library(data.table)
library(dbplyr)
library(dtplyr)
library(epiDisplay)
library(gmodels)
library(plyr)
library(stringi)
library(reshape2)
library(tidyselect)
library(tidyverse)
library(ggnewscale)
library(ggraph)
library(plotly)
library(tidygraph)
library(grDevices)
library(ggpattern)
library(scales)
library(patchwork)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(GUniFrac)
library(stringr)
library(metafor)
library(geepack)
library(broom)
library(ggvenn)
library(ggh4x)

### import the baseline subject phenotypes dataset from dbGap and name it 'base'
### base should have 400 obs of 6 vars

### import the VIRGO2 taxa count dataset from dbGap and name it 'counts'
### counts should have 549 obs of 645 vars

### prepare the VIRGO2 taxa relative abundance dataset using the VIRGO2 taxa count dataset from dbGap and supplemental VIRGO2 code files
### import the VIRGO2 taxa relative abundance dataset from dbGap and name it 'ra'
### ra should have 549 obs of 643 vars

### import the time-varying subject phenotypes dataset from dbGap and name it 'vary'
### vary should have 549 obs of 61 vars

# create function that is opposite of %in%
'%!in%' <- function(x, y)!('%in%'(x, y))



base <- read.delim("~/Documents/Mine CT clearance/Writing first epi paper/Code/dbGaP materials/UPDATED MATERIALS 082626/AFTER RESTRICT/CT_CLEAR_subject_phenotypes_baseline_DS.txt", header = T, sep = '\t')
counts <- read.delim("~/Documents/Mine CT clearance/Writing first epi paper/Code/dbGaP materials/UPDATED MATERIALS 082626/AFTER RESTRICT/CT_CLEAR_VIRGO2_taxa_count_table.txt", header = T, sep = '\t')
ra <- read.delim("~/Documents/Mine CT clearance/Writing first epi paper/Code/dbGaP materials/TEST RA DATASET FOR FINISHING CODE.txt", header = T, sep = '\t')
vary <- read.delim("~/Documents/Mine CT clearance/Writing first epi paper/Code/dbGaP materials/UPDATED MATERIALS 082626/AFTER RESTRICT/CT_CLEAR_subject_phenotypes_time_varying_DS.txt", header = T, sep = '\t')


#####################################
### prep full index visit dataset ###
#####################################

### merge base, vary, ra, counts

colnames(counts)[colnames(counts) != 'SAMPLE_ID'] <- paste0('nc_', colnames(counts)[colnames(counts) != 'SAMPLE_ID'])
index <- full_join(base, vary)
index <- full_join(index, ra)
index <- full_join(index, counts)
colnames(index)[1:grep('SAMPLE', colnames(index))] <- tolower(colnames(index)[1:grep('SAMPLE', colnames(index))])
# index should have 549 obs of 1352 vars



### factor variables

index$mgcst <- factor(index$mgcst)
index$mgcst_cat <- factor(index$mgcst_cat, levels = c('1_2', '3', '7_8_12', '9', '10', '11', '16', '17', '18', '19', '20', '21', '22', '23', '24_25'))
index$sub_cst <- factor(index$sub_cst)
index$cst_model <- factor(index$cst_model)
index$dom <- factor(index$dom, levels = c('crisp', 'gasseri', 'iners', 'jensenii', 'lachnocurva', 'gardnerella', 'bifidobacterium', 'other'))
index$race <- as.factor(index$race)
index$sex_weekly <- as.factor(index$sex_weekly)
index$bv_cat <- as.factor(index$bv_cat)
index$sex_part_cat <- as.factor(index$sex_part_cat)
index$condom30_any_never <- as.factor(index$condom30_any_never)
index$lub_vag_all <- as.factor(index$lub_vag_all)
index$drink6_bin <- as.factor(index$drink6_bin)



### rename gardnerella variables based on updated taxonomy
# Following DO NOT change: Gardnerella_piotii, Gardnerella_vaginalis, Gardnerella_spNov1, Gardnerella_spNov2

index <- index %>% rename(Gardnerella_leopoldii_leopoldii = Gardnerella_leopoldii,
                          Gardnerella_bivia = Gardnerella_vaginalis_A,
                          Gardnerella_rara = Gardnerella_vaginalis_B,
                          Gardnerella_greenwoodii = Gardnerella_vaginalis_C,
                          Gardnerella_washingtoni = Gardnerella_vaginalis_D,
                          Gardnerella_greenwoodii_intermedia = Gardnerella_vaginalis_E,
                          Gardnerella_hutchinsoni = Gardnerella_vaginalis_F,
                          Gardnerella_massiliensis = Gardnerella_vaginalis_H,
                          Gardnerella_leopoldii_swidsinskii = Gardnerella_swidsinskii,
                          Gardnerella_kenyensis = Gardnerella_sp003585735,
                          Gardnerella_leopoldii_aggregata = Gardnerella_sp003585845,
                          nc_Gardnerella_leopoldii_leopoldii = nc_Gardnerella_leopoldii,
                          nc_Gardnerella_bivia = nc_Gardnerella_vaginalis_A,
                          nc_Gardnerella_rara = nc_Gardnerella_vaginalis_B,
                          nc_Gardnerella_greenwoodii = nc_Gardnerella_vaginalis_C,
                          nc_Gardnerella_washingtoni = nc_Gardnerella_vaginalis_D,
                          nc_Gardnerella_greenwoodii_intermedia = nc_Gardnerella_vaginalis_E,
                          nc_Gardnerella_hutchinsoni = nc_Gardnerella_vaginalis_F,
                          nc_Gardnerella_massiliensis = nc_Gardnerella_vaginalis_H,
                          nc_Gardnerella_leopoldii_swidsinskii = nc_Gardnerella_swidsinskii,
                          nc_Gardnerella_kenyensis = nc_Gardnerella_sp003585735,
                          nc_Gardnerella_leopoldii_aggregata = nc_Gardnerella_sp003585845)






##########################################
### make CT detection plot -- figure 1 ###
##########################################

### restrict to vars of interest and create plotting dataset

plot <- index[, colnames(index) %in% c('subject_id', 'visnum', 'outcome_persist')]
plot$chlamydia_next <- ifelse(plot$outcome_persist == 1, 1, 0)
plot$visnum_next <- plot$visnum + 1
# plot should have 549 obs of 5 vars
plot <- plot[order(plot$subject_id, plot$visnum),]
facet <- as.data.frame(unique(plot$subject_id))
facet$facet <- c(rep(1, 80), rep(2, 80), rep(3, 80), rep(4, 80), rep(5, 80))
# facet should have 400 obs of 2 var
colnames(facet) <- c('subject_id', 'facet')
plot <- full_join(plot, facet)
# plot should have 549 obs of 6 vars

# shifting all events with a visit 6 to the left one, visit 6 only exists if missed a prior visit
# only four participants with a visit 6 included, and have no events before the event including visit 6
ids <- unique(plot$subject_id[plot$visnum_next == 6])
# ids should be 4 long
plot$visnum[plot$subject_id %in% ids] <- plot$visnum[plot$subject_id %in% ids] - 1
plot$visnum_next[plot$subject_id %in% ids] <- plot$visnum_next[plot$subject_id %in% ids] - 1

# add indicator to plot of if second visit in event is NOT also an index visit and needs to be plotted with different shape
plot <- plot[order(plot$subject_id, plot$visnum),]
plot$last <- ifelse(plot$subject_id != data.table::shift(plot$subject_id, -1), 1, 0)
plot$last[is.na(plot$last)] <- 1
plot$last[plot$outcome_persist == 0] <- 1

# add constant variable to use for 1-level color aes
plot$constant <- 1
# plot should have 549 obs of 8 vars

plot_ct <- ggplot(plot) +
  geom_segment(aes(x = visnum, xend = visnum_next, y = factor(subject_id), yend = factor(subject_id)),
               color = '#EB252F', linewidth = 0.3) +
  geom_point(aes(x = visnum, y = factor(subject_id), color = factor(constant)), plot, size = 0.55, show.legend = F) +
  scale_color_manual(values = c('#EB252F')) +
  new_scale('color') +
  geom_point(aes(x = visnum_next, y = factor(subject_id), color = factor(chlamydia_next, levels = c(1, 0))), plot[plot$last == 1 | (plot$last == 0 & plot$subject_id == data.table::shift(plot$subject_id, -1) & plot$visnum_next != data.table::shift(plot$visnum, -1)),], size = 0.8, shape = 4, show.legend = F) +
  scale_color_manual(values = c('#EB252F', '#3653F6')) +
  facet_wrap(~facet, scales = 'free_y', ncol = 5) +
  scale_x_continuous(breaks = c(1, 2, 3, 4, 5),
                     labels = c(0, 3, 6, 9, 12),
                     'Months in study') +
  scale_y_discrete(labels = NULL) +
  labs(x = 'Visit', y = 'Participant') +
  theme_light(base_size = 11) +
  theme(axis.ticks.x = element_blank(), strip.background = element_blank(), strip.text.x = element_blank(),
        axis.title.y = element_text(margin = margin(t = 0, r = 7, b = 0, l = 0)), axis.ticks.y = element_blank(), 
        axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        legend.margin = margin(-25, 0, 0, -7), legend.text = element_text(margin = margin(0, 0, 0, -1)))
# plot_ct






######################################################
### make STI venn diagram -- supplemental figure 6 ###
######################################################

cspp <- index$genomics_id[!is.na(index$genomics_id) & !is.na(index$mg_hologic) & !is.na(index$tv_hologic) & !is.na(index$gc_hologic) & !is.na(index$cspp_hologic) &
                               index$cspp_hologic == 1]
# cspp should be 76 long
mg <- index$genomics_id[!is.na(index$genomics_id) & !is.na(index$mg_hologic) & !is.na(index$tv_hologic) & !is.na(index$gc_hologic) & !is.na(index$cspp_hologic) &
                             index$mg_hologic == 1]
# mg should be 114 long
ng <- index$genomics_id[!is.na(index$genomics_id) & !is.na(index$mg_hologic) & !is.na(index$tv_hologic) & !is.na(index$gc_hologic) & !is.na(index$cspp_hologic) &
                             index$gc_hologic == 1]
# ng should be 22 long
tv <- index$genomics_id[!is.na(index$genomics_id) & !is.na(index$mg_hologic) & !is.na(index$tv_hologic) & !is.na(index$gc_hologic) & !is.na(index$cspp_hologic) &
                             index$tv_hologic == 1]
# tv should be 94 long

venn <- ggvenn(list(NG = ng, TV = tv, MG = mg, Candida = cspp), 
               fill_color = c('#66c2a5', '#7570b3', '#fc8d62', 'grey85'), fill_alpha = 0.6, 
               show_percentage = F, show_elements = F, text_size = 3, set_name_size = 3.5)
# venn






#######################################################################################
### plot of mgCSTs within each CST, CSTs within each mgCST -- supplemental figure 1 ###
#######################################################################################

### plot of mgCSTs within each CST

plot <- index[!is.na(index$sub_cst), colnames(index) %in% c('sub_cst', 'mgcst')]
plot$sub_cst <- paste0('CST ', plot$sub_cst)
plot$sub_cst <- factor(plot$sub_cst, labels = c('CST I-A, <i>L. crispatus</i> dominated',
                                                'CST I-B, <i>L. crispatus</i> dominated',
                                                'CST II, <i>L. gasseri</i> dominated',
                                                'CST III-A, <i>L. iners</i> dominated',
                                                'CST III-B, <i>L. iners</i> predominated',
                                                'CST IV-A, "<i>Ca.</i> L. vaginae" predominated',
                                                'CST IV-B, <i>Gardnerella</i> predominated',
                                                'CST IV-C0, relatively even with <i>Prevotella</i>',
                                                'CST IV-C1, <i>Streptococcus</i> dominated',
                                                'CST IV-C3, <i>Bifidobacterium</i> dominated',
                                                'CST V, <i>L. jensenii</i> dominated'))
# plot should have 544 obs of 2 vars

plot_cst_mgcst <- ggplot(plot, aes(x = mgcst, fill = mgcst, color = mgcst)) +
  geom_bar(aes(mgcst), key_glyph = draw_key_point) +
  scale_fill_manual(values = c('#FD2608', # 1
                               '#F44B5E', # 2
                               '#F07084', # 3
                               '#85C619', # 7
                               '#B4DB29', # 8
                               '#FC8602', # 9
                               '#ffa352', # 10
                               '#ffbf8a', # 11
                               '#FFFF00', # 12
                               '#3b7b78', # 16
                               '#94d0cc', # 17
                               '#2D319A', # 18
                               '#3D43A2', # 19
                               '#464DA6', # 20
                               '#686EB7', # 21
                               '#6E7DBB', # 22
                               '#879CC9', # 23
                               '#C2F6C2', # 24
                               'grey'), # 25
                    labels = c(expression(paste('1, ', italic('L. crispatus'), '')),
                               expression(paste('2, ', italic('L. crispatus'), '')),
                               expression(paste('3, ', italic('L. crispatus'), '')),
                               expression(paste('7, ', italic('L. gasseri'), '')),
                               expression(paste('8, ', italic('L. gasseri'), '')),
                               expression(paste('9, ', italic('L. iners'), '')),
                               expression(paste('10, ', italic('L. iners'), '')),
                               expression(paste('11, ', italic('L. iners'), '')),
                               expression(paste('12, ', italic('L. jensenii'), '')),
                               expression(paste('16, "', italic('Ca.'), ' L. vaginae"')),
                               expression(paste('17, "', italic('Ca.'), ' L. vaginae"')),
                               expression(paste('18, ', italic('Gardnerella'), '')),
                               expression(paste('19, ', italic('Gardnerella'), '')),
                               expression(paste('20, ', italic('Gardnerella'), '')),
                               expression(paste('21, ', italic('Gardnerella'), '')),
                               expression(paste('22, ', italic('Gardnerella'), '')),
                               expression(paste('23, ', italic('Gardnerella'), '')),
                               expression(paste('24, ', italic('B. breve'), '')),
                               '25, Other'),
                    'mgCST, characteristic taxon') +
  scale_color_manual(values = c('#FD2608', # 1
                                '#F44B5E', # 2
                                '#F07084', # 3
                                '#85C619', # 7
                                '#B4DB29', # 8
                                '#FC8602', # 9
                                '#ffa352', # 10
                                '#ffbf8a', # 11
                                '#FFFF00', # 12
                                '#3b7b78', # 16
                                '#94d0cc', # 17
                                '#2D319A', # 18
                                '#3D43A2', # 19
                                '#464DA6', # 20
                                '#686EB7', # 21
                                '#6E7DBB', # 22
                                '#879CC9', # 23
                                '#C2F6C2', # 24
                                'grey')) + # 25
  guides(fill = guide_legend(override.aes = list(shape = 22, size = 5), ncol = 2),
         color = 'none') +
  facet_wrap(~sub_cst, ncol = 4) +
  labs(x = 'mgCST', y = 'Number of index visit CVL') +
  theme_light(base_size = 10) +
  theme(legend.position = c(0.8825, 0.125), legend.key.size = unit(1, 'char'),  legend.text = element_text(size = 8),
        axis.text.x = element_text(size = 7.5),
        strip.text = ggtext::element_markdown(), strip.background = element_rect(fill = 'grey40'))
# plot_cst_mgcst



### plot of CSTs within each mgCST

plot <- index[!is.na(index$sub_cst), colnames(index) %in% c('sub_cst', 'mgcst')]
plot <- plot %>% group_by(mgcst, sub_cst) %>% summarize(n = n())
plot$sub_cst <- gsub('CST ', '', plot$sub_cst)
plot$mgcst <- as.numeric(as.character(plot$mgcst))
plot$mgcst <- factor(plot$mgcst,
                     labels = c('1', '2', '3',
                                '7', '8',
                                '9', '10', '11', '12',
                                '16', '17',
                                '18', '19', '20', '21', '22', '23',
                                '24', '25'))
# plot should have 50 obs of 3 vars

plot_mgcst_cst <- ggplot(plot, aes(x = mgcst, y = n, fill = fct_rev(sub_cst), color = fct_rev(sub_cst))) +
  geom_bar(stat = 'identity', key_glyph = draw_key_point) +
  scale_fill_manual(values = c('#FAE50D', '#98C999', '#EF53A7', '#989898', '#122FAB', '#448A73', '#F8A40E', '#FF7200', '#86C61A', '#FDB5BF', '#FE0308'),
                    labels = c(expression(paste('V, ', italic('L. jensenii'), '')),
                               expression(paste('IV-C3, ', italic('Bifidobacterium'), '')),
                               expression(paste('IV-C1, ', italic('Streptococcus'), '')),
                               expression(paste('IV-C0, even with ', italic('Prevotella'), '')),
                               expression(paste('IV-B, ', italic('Gardnerella'), '')),
                               expression(paste('IV-A, "', italic('Ca.'), ' L. vaginae"')),
                               expression(paste('III-B, ', italic('L. iners'), '')),
                               expression(paste('III-A, ', italic('L. iners'), '')),
                               expression(paste('II, ', italic('L. gasseri'), '')),
                               expression(paste('I-B, ', italic('L. crispatus'), '')),
                               expression(paste('I-A, ', italic('L. crispatus'), ''))),
                    'CST,\ncharacteristic taxon') +
  scale_color_manual(values = c('#FAE50D', '#98C999', '#EF53A7', '#989898', '#122FAB', '#448A73', '#F8A40E', '#FF7200', '#86C61A', '#FDB5BF', '#FE0308')) +
  guides(fill = guide_legend(override.aes = list(shape = 22, size = 5), reverse = T),
         color = 'none') +
  labs(x = 'mgCST', y = 'Number of index visit CVL') +
  theme_light(base_size = 12) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        legend.key.size = unit(1, 'char'),  legend.text = element_text(size = 8))
# plot_mgcst_cst






################
### LA plots ###
################

### histogram of dla_avg --  in supplemental figure 2

label_dla <- paste0('N = ', sum(!is.na(index$dla_avg) & index$dla_avg_gte_06 == 1), ' (', round(((sum(!is.na(index$dla_avg) & index$dla_avg_gte_06 == 1) / nrow(index))*100), digits = 0), '%) with high D-LA',
                    '\n',
                    'N = ', sum(!is.na(index$dla_avg) & index$dla_avg_gte_06 == 0), ' (', round(((sum(!is.na(index$dla_avg) & index$dla_avg_gte_06 == 0) / nrow(index))*100), digits = 0), '%) with low D-LA',
                    '\n',
                    '       (includes ', sum(!is.na(index$dla_avg) & index$dla_avg == min(index$dla_avg[!is.na(index$dla_avg)])), ' with D-LA below LLOQ)',
                    '\n',
                    'N = ', sum(is.na(index$dla_avg)), ' (', round(((sum(is.na(index$dla_avg)) / nrow(index))*100), digits = 0), '%) missing data')
hist_dla <- ggplot(index, aes(x = dla_avg)) +
  geom_histogram(binwidth = 0.05, boundary = 0.025, position = 'dodge', color = 'grey35') +
  scale_y_continuous(limits = c(0, 215), expand = c(0, 0)) +
  geom_vline(xintercept = 0.6, linewidth = 0.4, color = 'red') +
  annotate(geom = 'text', x = 0.75, y = 150, hjust = 0,
           label = 'Cutoff for high versus low D-LA,\n0.6 mM', color = 'black', size = 2.3, fontface = 'bold') +
  annotate(geom = 'text', x = 5.25, y = 150, hjust = 0,
           label = label_dla, color = 'black', size = 2.3, fontface = 'bold') +
  xlab('D-LA level in CVL (mM)') +
  ylab('N index visit CVL')+
  theme_light(base_size = 8.5)
# hist_dla



### histogram of lla_avg --  in supplemental figure 2

label_lla <- paste0('N = ', sum(!is.na(index$lla_avg) & index$lla_avg_gte_122 == 1), ' (', round(((sum(!is.na(index$lla_avg) & index$lla_avg_gte_122 == 1) / nrow(index))*100), digits = 0), '%) with high L-LA',
                    '\n',
                    'N = ', sum(!is.na(index$lla_avg) & index$lla_avg_gte_122 == 0), ' (', round(((sum(!is.na(index$lla_avg) & index$lla_avg_gte_122 == 0) / nrow(index))*100), digits = 0), '%) with low L-LA',
                    '\n',
                    '       (includes ', sum(!is.na(index$lla_avg) & index$lla_avg == min(index$lla_avg[!is.na(index$lla_avg)])), ' with L-LA below LLOQ)',
                    '\n',
                    'N = ', sum(is.na(index$lla_avg)), ' (', round(((sum(is.na(index$lla_avg)) / nrow(index))*100), digits = 0), '%) missing data')
hist_lla <- ggplot(index, aes(x = lla_avg)) +
  geom_histogram(binwidth = 0.05, boundary = 0.025, position = 'dodge', color = 'grey35') +
  scale_y_continuous(limits = c(0, 95), expand = c(0, 0)) +
  geom_vline(xintercept = (1.22), linewidth = 0.4, color = 'red') +
  annotate(geom = 'text', x = 1.35, y = 62.5, hjust = 0,
           label = 'Cutoff for high versus low L-LA,\n1.22 mM', color = 'black', size = 2.3, fontface = 'bold') +
  annotate(geom = 'text', x = 5.25, y = 62.5, hjust = 0,
           label = label_lla, color = 'black', size = 2.3, fontface = 'bold') +
  xlab('L-LA level in CVL (mM)') +
  ylab('N index visit CVL')+
  theme_light(base_size = 8.5)
# hist_lla



### generate dataframe for dot + box plots

plot <- index[!is.na(index$mgcst) & !is.na(index$ph) & !is.na(index$dla_avg), colnames(index) %in% c('genomics_id', 'dla_avg', 'lla_avg', 'ph_gt_45', 'ph', 'dla_avg_gte_06', 'lla_avg_gte_122', 'mgcst', 'dom', 'outcome_persist')]
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'ph_gt_45', 'mgcst', 'dom', 'outcome_persist', 'dla_avg_gte_06', 'lla_avg_gte_122'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'ph_gt_45', 'mgcst', 'dom', 'outcome_persist', 'dla_avg_gte_06', 'lla_avg_gte_122')])
# exclude two observations with highest D-LA levels for ease of viewing rest of plot
plot$value[!is.na(plot$value) & plot$value > 7.5 & plot$variable == 'dla_avg'] <- NA
# plot should have 1611 obs of 9 vars



### ph and LA by clearance status -- in figure 3

# code values for prevalence of high pH bar plot
plot$high_ph <- NA
plot$high_ph[grep('0', plot$outcome_persist)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & index$outcome_persist == 0] == 1) / sum(index$outcome_persist[!is.na(index$ph_gt_45)] == 0))*100
plot$high_ph[grep('1', plot$outcome_persist)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & index$outcome_persist == 1] == 1) / sum(index$outcome_persist[!is.na(index$ph_gt_45)] == 1))*100
plot$value[plot$variable == 'ph'] <- NA
# plot should have 1611 obs of 10 vars

ph_la_persist_1 <- ggplot(plot) +
  geom_bar(aes(x = factor(outcome_persist, levels = c(0, 1), labels = c('Clearance', 'Persistence')), y = high_ph), stat = 'identity', width = 0.8) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), labels = c('0', '20', '40', '60', '80', '100'), expand = c(0.025, 0.05), limits = c(0, 100)) +
  xlab('Index visit type') +
  ylab('Prevalence (%)') +
  labs(title = 'High vaginal pH (>4.5)') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 3), 'pt'))

ph_la_persist_2 <- ggplot(plot[plot$variable == 'dla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(outcome_persist, levels = c(0, 1), labels = c('Clearance', 'Persistence')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(outcome_persist, levels = c(0, 1), labels = c('Clearance', 'Persistence')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('Index visit type') +
  ylab('Level in CVL (mM)') +
  labs(title = 'D-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 10), 'pt'))

ph_la_persist_3 <- ggplot(plot[plot$variable == 'lla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(outcome_persist, levels = c(0, 1), labels = c('Clearance', 'Persistence')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(outcome_persist, levels = c(0, 1), labels = c('Clearance', 'Persistence')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('Index visit type') +
  ylab('Level in CVL (mM)') +
  labs(title = 'L-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 3, 0, 10), 'pt'))

# patchwork together
# (ph_la_persist <- (ph_la_persist_1 | 
#                        ph_la_persist_2 |
#                        ph_la_persist_3)) 



### ph and la by high/low ph --  in supplemental figure 2

# code values for prevalence of high pH bar plot
plot$high_ph <- NA
plot$high_ph[grep('0', plot$ph_gt_45)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & index$ph_gt_45 == 0] == 1) / sum(index$ph_gt_45[!is.na(index$ph_gt_45)] == 0))*100
plot$high_ph[grep('1', plot$ph_gt_45)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & index$ph_gt_45 == 1] == 1) / sum(index$ph_gt_45[!is.na(index$ph_gt_45)] == 1))*100

ph_la_45_1 <- ggplot(plot) +
  geom_bar(aes(x = factor(ph_gt_45, levels = c(0, 1), labels = c('Low', 'High')), y = high_ph), stat = 'identity', width = 0.8) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), labels = c('0', '20', '40', '60', '80', '100'), expand = c(0.025, 0.05), limits = c(0, 100)) +
  xlab('Vaginal pH') +
  ylab('Prevalence (%)') +
  labs(title = 'High vaginal pH (>4.5)') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 3), 'pt'))

ph_la_45_2 <- ggplot(plot[plot$variable == 'dla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(ph_gt_45, levels = c(0, 1), labels = c('Low', 'High')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(ph_gt_45, levels = c(0, 1), labels = c('Low', 'High')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('Vaginal pH') +
  ylab('Level in CVL (mM)') +
  labs(title = 'D-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 10), 'pt'))

ph_la_45_3 <- ggplot(plot[plot$variable == 'lla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(ph_gt_45, levels = c(0, 1), labels = c('Low', 'High')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(ph_gt_45, levels = c(0, 1), labels = c('Low', 'High')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('Vaginal pH') +
  ylab('Level in CVL (mM)') +
  labs(title = 'L-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 3, 0, 10), 'pt'))

# patchwork together
# (ph_la_45 <- (ph_la_45_1 | 
#                        ph_la_45_2 |
#                        ph_la_45_3)) 




### ph and la by high/low D-LA --  in supplemental figure 2

# code values for prevalence of high pH bar plot
plot$high_ph <- NA
plot$high_ph[grep('0', plot$dla_avg_gte_06)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$dla_avg_gte_06) & index$dla_avg_gte_06 == 0] == 1) / sum(index$dla_avg_gte_06[!is.na(index$ph_gt_45) & !is.na(index$dla_avg_gte_06)] == 0))*100
plot$high_ph[grep('1', plot$dla_avg_gte_06)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$dla_avg_gte_06) & index$dla_avg_gte_06 == 1] == 1) / sum(index$dla_avg_gte_06[!is.na(index$ph_gt_45) & !is.na(index$dla_avg_gte_06)] == 1))*100

ph_la_06_1 <- ggplot(plot) +
  geom_bar(aes(x = factor(dla_avg_gte_06, levels = c(1, 0), labels = c('High', 'Low')), y = high_ph), stat = 'identity', width = 0.8) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), labels = c('0', '20', '40', '60', '80', '100'), expand = c(0.025, 0.05), limits = c(0, 100)) +
  xlab('D-LA level') +
  ylab('Prevalence (%)') +
  labs(title = 'High vaginal pH (>4.5)') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 3), 'pt'))

ph_la_06_2 <- ggplot(plot[plot$variable == 'dla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(dla_avg_gte_06, levels = c(1, 0), labels = c('High', 'Low')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(dla_avg_gte_06, levels = c(1, 0), labels = c('High', 'Low')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('D-LA level') +
  ylab('Level in CVL (mM)') +
  labs(title = 'D-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 10), 'pt'))

ph_la_06_3 <- ggplot(plot[plot$variable == 'lla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(dla_avg_gte_06, levels = c(1, 0), labels = c('High', 'Low')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(dla_avg_gte_06, levels = c(1, 0), labels = c('High', 'Low')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('D-LA level') +
  ylab('Level in CVL (mM)') +
  labs(title = 'L-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 3, 0, 10), 'pt'))

# patchwork together
# (ph_la_06 <- (ph_la_06_1 | 
#                        ph_la_06_2 |
#                        ph_la_06_3)) 



### ph and la by high/low L-LA --  in supplemental figure 2

# code values for prevalence of high pH bar plot
plot$high_ph <- NA
plot$high_ph[grep('0', plot$lla_avg_gte_122)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$lla_avg_gte_122) & index$lla_avg_gte_122 == 0] == 1) / sum(index$lla_avg_gte_122[!is.na(index$ph_gt_45) & !is.na(index$lla_avg_gte_122)] == 0))*100 # fifth row is lla_avg_gte_122 == 0
plot$high_ph[grep('1', plot$lla_avg_gte_122)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$lla_avg_gte_122) & index$lla_avg_gte_122 == 1] == 1) / sum(index$lla_avg_gte_122[!is.na(index$ph_gt_45) & !is.na(index$lla_avg_gte_122)] == 1))*100 # first row is lla_avg_gte_122 == 1

ph_la_122_1 <- ggplot(plot) +
  geom_bar(aes(x = factor(lla_avg_gte_122, levels = c(1, 0), labels = c('High', 'Low')), y = high_ph), stat = 'identity', width = 0.8) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), labels = c('0', '20', '40', '60', '80', '100'), expand = c(0.025, 0.05), limits = c(0, 100)) +
  xlab('L-LA level') +
  ylab('Prevalence (%)') +
  labs(title = 'High vaginal pH (>4.5)') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 3), 'pt'))

ph_la_122_2 <- ggplot(plot[plot$variable == 'dla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(lla_avg_gte_122, levels = c(1, 0), labels = c('High', 'Low')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(lla_avg_gte_122, levels = c(1, 0), labels = c('High', 'Low')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('L-LA level') +
  ylab('Level in CVL (mM)') +
  labs(title = 'D-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 10, 0, 10), 'pt'))

ph_la_122_3 <- ggplot(plot[plot$variable == 'lla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(lla_avg_gte_122, levels = c(1, 0), labels = c('High', 'Low')), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(lla_avg_gte_122, levels = c(1, 0), labels = c('High', 'Low')), y = value), width = 0.25, height = 0.03, size = 0.1, shape = 20) +
  xlab('L-LA level') +
  ylab('Level in CVL (mM)') +
  labs(title = 'L-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8),
        plot.margin = unit(c(0, 3, 0, 10), 'pt'))

# patchwork together
# (ph_la_122 <- (ph_la_122_1 | 
#                        ph_la_122_2 |
#                        ph_la_122_3)) 



### ph and la by mgCST --  in supplemental figure 2

# code values for prevalence of high pH bar plot
plot$high_ph <- NA
plot$high_ph[grep('^1$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 1] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 1))*100
plot$high_ph[grep('^2$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 2] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 2))*100
plot$high_ph[grep('^3$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 3] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 3))*100
plot$high_ph[grep('^7$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 7] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 7))*100
plot$high_ph[grep('^8$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 8] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 8))*100
plot$high_ph[grep('^9$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 9] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 9))*100
plot$high_ph[grep('^10$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 10] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 10))*100
plot$high_ph[grep('^11$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 11] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 11))*100
plot$high_ph[grep('^12$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 12] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 12))*100
plot$high_ph[grep('^16$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 16] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 16))*100
plot$high_ph[grep('^17$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 17] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 17))*100
plot$high_ph[grep('^18$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 18] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 18))*100
plot$high_ph[grep('^19$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 19] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 19))*100
plot$high_ph[grep('^20$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 20] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 20))*100
plot$high_ph[grep('^21$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 21] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 21))*100
plot$high_ph[grep('^22$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 22] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 22))*100
plot$high_ph[grep('^23$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 23] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 23))*100
plot$high_ph[grep('^24$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 24] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 24))*100
plot$high_ph[grep('^25$', plot$mgcst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$mgcst) & index$mgcst == 25] == 1) / sum(index$mgcst[!is.na(index$ph_gt_45) & !is.na(index$mgcst)] == 25))*100

ph_la_mgcst_1 <- ggplot(plot) +
  geom_bar(aes(x = factor(mgcst), y = high_ph), stat = 'identity', width = 0.8) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), labels = c('0', '20', '40', '60', '80', '100'), expand = c(0.025, 0.05), limits = c(0, 100)) +
  xlab('') +
  ylab('Prevalence (%)') +
  labs(title = 'High vaginal pH (>4.5)') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8.65),
        plot.margin = unit(c(0, 10, 0, 3), 'pt'))

ph_la_mgcst_2 <- ggplot(plot[plot$variable == 'dla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(mgcst), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(mgcst), y = value, color = factor(mgcst)), width = 0.25, height = 0.03, size = 0.1, shape = 20, show.legend = F) +
  scale_color_manual(values = c('#FD2608', # 1
                                '#F44B5E', # 2
                                '#F07084', # 3
                                '#85C619', # 7
                                '#B4DB29', # 8
                                '#FC8602', # 9
                                '#ffa352', # 10
                                '#ffbf8a', # 11
                                '#FFFF00', # 12
                                '#3b7b78', # 16
                                '#94d0cc', # 17
                                '#2D319A', # 18
                                '#3D43A2', # 19
                                '#464DA6', # 20
                                '#686EB7', # 21
                                '#6E7DBB', # 22
                                '#879CC9', # 23
                                '#C2F6C2', # 24
                                'grey')) + # 25
  xlab('') +
  ylab('Level in CVL (mM)') +
  labs(title = 'D-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8.65),
        plot.margin = unit(c(0, 10, 0, 10), 'pt'))

ph_la_mgcst_3 <- ggplot(plot[plot$variable == 'lla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(mgcst), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(mgcst), y = value, color = factor(mgcst)), width = 0.25, height = 0.03, size = 0.1, shape = 20, show.legend = F) +
  scale_color_manual(values = c('#FD2608', # 1
                                '#F44B5E', # 2
                                '#F07084', # 3
                                '#85C619', # 7
                                '#B4DB29', # 8
                                '#FC8602', # 9
                                '#ffa352', # 10
                                '#ffbf8a', # 11
                                '#FFFF00', # 12
                                '#3b7b78', # 16
                                '#94d0cc', # 17
                                '#2D319A', # 18
                                '#3D43A2', # 19
                                '#464DA6', # 20
                                '#686EB7', # 21
                                '#6E7DBB', # 22
                                '#879CC9', # 23
                                '#C2F6C2', # 24
                                'grey')) + # 25
  xlab('mgCST') +
  ylab('Level in CVL (mM)') +
  labs(title = 'L-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8.65),
        plot.margin = unit(c(0, 3, 0, 10), 'pt'))

# patchwork together
# (ph_la_mgcst <- (ph_la_mgcst_1 / 
#                 ph_la_mgcst_2 /
#                 ph_la_mgcst_3)) 



### scatter plot of ph v LA --  in supplemental figure 2

# generate plot dataframe
plot <- index[!is.na(index$mgcst) & !is.na(index$ph) & !is.na(index$dla_avg), colnames(index) %in% c('genomics_id', 'dla_avg', 'lla_avg', 'ph', 'ph_lte_45', 'dla_avg_gte_06', 'lla_avg_gte_122', 'mgcst', 'dom', 'outcome_persist')]
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'mgcst', 'dom', 'outcome_persist', 'ph_lte_45', 'dla_avg_gte_06', 'lla_avg_gte_122', 'ph'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'mgcst', 'dom', 'outcome_persist', 'ph_lte_45', 'dla_avg_gte_06', 'lla_avg_gte_122', 'ph')])
# exclude two highest D-LA levels
plot$value[!is.na(plot$value) & plot$value > 7.5 & plot$variable == 'dla_avg'] <- NA
# plot should have 1074 obs of 10 vars

# going to add random small noise to pH values because want to jitter them vertically but not LA values, but want to present as facets alongside each other
plot$value[plot$variable == 'ph'] <- plot$value[plot$variable == 'ph'] + runif(n = length(unique(plot$genomics_id)), min = -0.03, max = 0.03)

# recoding variable so can have subscripts in facet labels
plot$variable <- as.character(plot$variable)
plot$variable[plot$variable == 'ph'] <- 'pH'
plot$variable[plot$variable == 'dla_avg'] <- 'D-LA (mM)'
plot$variable[plot$variable == 'lla_avg'] <- 'L-LA (mM)'
plot$variable <- factor(plot$variable, levels = c('pH', 'D-LA (mM)', 'L-LA (mM)'))

ph_v_la <- ggplot(plot) +
  geom_smooth(aes(x = ph, y = value), color = 'black') +
  geom_jitter(aes(x = ph, y = value, color = factor(mgcst)), size = 0.55, shape = 20, height = 0.025, width = 0.06) +
  scale_color_manual(values = c('#FD2608', # 1
                                '#F44B5E', # 2
                                '#F07084', # 3
                                '#85C619', # 7
                                '#B4DB29', # 8
                                '#FC8602', # 9
                                '#ffa352', # 10
                                '#ffbf8a', # 11
                                '#FFFF00', # 12
                                '#3b7b78', # 16
                                '#94d0cc', # 17
                                '#2D319A', # 18
                                '#3D43A2', # 19
                                '#464DA6', # 20
                                '#686EB7', # 21
                                '#6E7DBB', # 22
                                '#879CC9', # 23
                                '#C2F6C2', # 24
                                'grey'),
                     'mgCST') + # 25
  guides(color = guide_legend(override.aes = list(size = 1.75), ncol = 2)) +
  facet_wrap(~factor(variable, labels = c('D-LA', 'L-LA')), scales = 'free') +
  ylab('LA isomer level in CVL (mM)') +
  xlab('Vaginal pH') +
  theme_light(base_size = 8.5) +
  theme(strip.background = element_rect(fill = 'grey40'), legend.text = element_text(margin = margin(0, 0, 0, -0.25), size = 7))
# ph_v_la



### dot + box plots with CST

# generate plot dataframe
plot <- index[!is.na(index$mgcst) & !is.na(index$ph) & !is.na(index$dla_avg), colnames(index) %in% c('genomics_id', 'dla_avg', 'lla_avg', 'ph_gt_45', 'ph', 'dla_avg_gte_06', 'lla_avg_gte_122', 'mgcst', 'sub_cst', 'outcome_persist')]
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'ph_gt_45', 'mgcst', 'sub_cst', 'outcome_persist', 'dla_avg_gte_06', 'lla_avg_gte_122'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'ph_gt_45', 'mgcst', 'sub_cst', 'outcome_persist', 'dla_avg_gte_06', 'lla_avg_gte_122')])
# exclude two observations with highest D-LA levels for ease of viewing rest of plot
plot$value[!is.na(plot$value) & plot$value > 7.5 & plot$variable == 'dla_avg'] <- NA
# plot should have 1611 obs of 9 vars

# ph and la by CST --  in supplemental figure 2

# code values for prevalence of high pH bar plot
plot$high_ph <- NA
plot$high_ph[grep('III-A', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'III-A'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'III-A'))*100 # first row - III-A
plot$high_ph[grep('IV-B', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'IV-B'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'IV-B'))*100 # second row - IV-B
plot$high_ph[grep('^I-A$', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'I-A'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'I-A'))*100 # fifth row - I-A
plot$high_ph[grep('IV-A', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'IV-A'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'IV-A'))*100 # seventh row - IV-A
plot$high_ph[grep('III-B', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'III-B'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'III-B'))*100 # 14th row - III-B
plot$high_ph[grep('^V$', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'V'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'V'))*100 # 21st row - V
plot$high_ph[grep('^I-B$', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'I-B'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'I-B'))*100 # 29th row - I-B
plot$high_ph[grep('IV-C3', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'IV-C3'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'IV-C3'))*100 # 41st row - IV-C3
plot$high_ph[grep('IV-C1', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'IV-C1'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'IV-C1'))*100 # 48th row - IV-C1
plot$high_ph[grep('^II$', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'II'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'II'))*100 # 96th row - II
plot$high_ph[grep('IV-C0', plot$sub_cst)[1]] <- (sum(index$ph_gt_45[!is.na(index$ph_gt_45) & !is.na(index$sub_cst) & index$sub_cst == 'IV-C0'] == 1) / sum(index$sub_cst[!is.na(index$ph_gt_45) & !is.na(index$sub_cst)] == 'IV-C0'))*100 # 224th row - IV-C0
# plot should have 1611 obs of 10 vars

ph_la_cst_1 <- ggplot(plot) +
  geom_bar(aes(x = factor(sub_cst), y = high_ph), stat = 'identity', width = 0.8) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80, 100), labels = c('0', '20', '40', '60', '80', '100'), expand = c(0.025, 0.05), limits = c(0, 100)) +
  xlab('') +
  ylab('Prevalence (%)') +
  labs(title = 'High vaginal pH (>4.5)') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8.65),
        plot.margin = unit(c(0, 10, 0, 3), 'pt'))

ph_la_cst_2 <- ggplot(plot[plot$variable == 'dla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(sub_cst), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(sub_cst), y = value, color = factor(sub_cst)), width = 0.25, height = 0.03, size = 0.1, shape = 20, show.legend = F) +
  scale_color_manual(values = c('#FE0308', '#FDB5BF', '#86C61A', '#FF7200', '#F8A40E', '#448A73', '#122FAB', '#989898', '#EF53A7', '#98C999', '#FAE50D')) +
  xlab('') +
  ylab('Level in CVL (mM)') +
  labs(title = 'D-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8.65),
        plot.margin = unit(c(0, 10, 0, 10), 'pt'))

ph_la_cst_3 <- ggplot(plot[plot$variable == 'lla_avg',]) +
  geom_boxplot(lwd = 0.25, aes(x = factor(sub_cst), y = value), outliers = F, lwd = 0.25) +
  geom_jitter(aes(x = factor(sub_cst), y = value, color = factor(sub_cst)), width = 0.25, height = 0.03, size = 0.1, shape = 20, show.legend = F) +
  scale_color_manual(values = c('#FE0308', '#FDB5BF', '#86C61A', '#FF7200', '#F8A40E', '#448A73', '#122FAB', '#989898', '#EF53A7', '#98C999', '#FAE50D')) +
  xlab('CST') +
  ylab('Level in CVL (mM)') +
  labs(title = 'L-LA') +
  theme_light(base_size = 8.5) +
  theme(axis.title.x = element_text(margin = margin(t = 7, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(size = 7.75),
        plot.title = element_text(hjust = 0.5, size = 8.65),
        plot.margin = unit(c(0, 3, 0, 10), 'pt'))

# patchwork together
# (ph_la_cst <- (ph_la_cst_1 / 
#                    ph_la_cst_2 /
#                    ph_la_cst_3)) 



### scatter plot of ph v LA colored by CST --  in supplemental figure 2

# generate plot dataframe
plot <- index[!is.na(index$mgcst) & !is.na(index$ph) & !is.na(index$dla_avg), colnames(index) %in% c('genomics_id', 'dla_avg', 'lla_avg', 'ph', 'ph_lte_45', 'dla_avg_gte_06', 'lla_avg_gte_122', 'mgcst', 'sub_cst', 'outcome_persist')]
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'mgcst', 'sub_cst', 'outcome_persist', 'ph_lte_45', 'dla_avg_gte_06', 'lla_avg_gte_122', 'ph'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'mgcst', 'sub_cst', 'outcome_persist', 'ph_lte_45', 'dla_avg_gte_06', 'lla_avg_gte_122', 'ph')])
# exclude two observations with highest D-LA levels for ease of viewing rest of plot
plot$value[!is.na(plot$value) & plot$value > 7.5 & plot$variable == 'dla_avg'] <- NA
# plot should have 1074 obs of 10 vars

# going to add random small noise to pH values because want to jitter them vertically but not LA values, but want to present as facets alongside each other
plot$value[plot$variable == 'ph'] <- plot$value[plot$variable == 'ph'] + runif(n = length(unique(plot$genomics_id)), min = -0.03, max = 0.03)

# recoding variable so can have subscripts in facet labels
plot$variable <- as.character(plot$variable)
plot$variable[plot$variable == 'ph'] <- 'pH'
plot$variable[plot$variable == 'dla_avg'] <- 'D-LA (mM)'
plot$variable[plot$variable == 'lla_avg'] <- 'L-LA (mM)'
plot$variable <- factor(plot$variable, levels = c('pH', 'D-LA (mM)', 'L-LA (mM)'))

ph_v_la_cst <- ggplot(plot) +
  geom_smooth(aes(x = ph, y = value), color = 'black') +
  geom_jitter(aes(x = ph, y = value, color = factor(sub_cst)), size = 0.55, shape = 20, height = 0.025, width = 0.06) +
  scale_color_manual(values = c('#FE0308', '#FDB5BF', '#86C61A', '#FF7200', '#F8A40E', '#448A73', '#122FAB', '#989898', '#EF53A7', '#98C999', '#FAE50D'),
                     'CST') +
  guides(color = guide_legend(override.aes = list(size = 1.75), ncol = 1)) +
  facet_wrap(~factor(variable, labels = c('D-LA', 'L-LA')), scales = 'free') +
  ylab('LA isomer level in CVL (mM)') +
  xlab('Vaginal pH') +
  theme_light(base_size = 8.5) +
  theme(strip.background = element_rect(fill = 'grey40'))
# ph_v_la_cst






##################################################
### stacked bar of index visits -- in figure 3 ###
##################################################

### identify taxa with top 25 mean relative abundances among clearance and among persistence to plot

means_clear <- colSums(index[index$outcome_persist == 0, 67:708], na.rm = T) / sum(index$outcome_persist == 0)
names(means_clear) <- colnames(index)[67:708]
means_clear <- sort(means_clear, decreasing = T)
top_clear <- c(names(means_clear)[1:25])
# top_clear should have 25 elements

means_per <- colSums(index[index$outcome_persist == 1, 67:708], na.rm = T) / sum(index$outcome_persist == 1)
names(means_per) <- colnames(index)[67:708]
means_per <- sort(means_per, decreasing = T)
top_per <- c(names(means_per)[1:25])
# top_per should have 25 elements

# add gasseri and b breve
top <- unique(c(top_clear, top_per, 'Lactobacillus_gasseri', 'Bifidobacterium_breve'))
# top should be 30 long



### generate wide dataframe limited to variables of interest, add variable for 'other' rel abundance
# add extra taxon RA variables to NOT lengthen and to use for ease of sorting order for plotting

plot <- index[!is.na(index$mgcst), colnames(index) %in% c('genomics_id', 'outcome_persist', 'mg_hologic', 'tv_hologic', 'gc_hologic', 'cspp_hologic', 'gardnerella_genus', 'mgcst', top)]
plot$crisp <- plot$Lactobacillus_crispatus
plot$gass <- plot$Lactobacillus_gasseri
plot$iners <- plot$Lactobacillus_iners
plot$jens <- plot$Lactobacillus_jensenii
plot$bif <- plot$Bifidobacterium_breve
plot$lachno <- plot$Ca_Lachnocurva_vaginae
plot$other <- 1 - rowSums(plot[, 9:(ncol(plot) - 6)], na.rm = T)
# plot should have 544 obs of 45 vars

# convert to long
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'outcome_persist', 'mg_hologic', 'tv_hologic', 'gc_hologic', 'cspp_hologic', 
                                   'mgcst', 'gardnerella_genus', 'crisp', 'gass', 'iners', 'jens', 'lachno', 'bif'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'outcome_persist', 'mg_hologic', 'tv_hologic', 'gc_hologic', 'cspp_hologic', 
                                                                            'mgcst', 'gardnerella_genus', 'crisp', 'gass', 'iners', 'jens', 'lachno', 'bif')])
plot <- plot %>% dplyr::rename(bug = variable,
                               ra = value)
# plot should have 16864 obs of 16 vars

# factor bug for desired plotting order for taxa (alphabetical) to color plot by
plot$bug <- factor(plot$bug, levels = c('Berryella_sp001552935',
                                        'Bifidobacterium_breve',
                                        'Ca_Lachnocurva_vaginae',
                                        'Escherichia_coli', 
                                        'Fannyhessea_vaginae',
                                        'Gardnerella',
                                        'Gardnerella_bivia', 
                                        'Gardnerella_greenwoodii',
                                        'Gardnerella_hutchinsoni',
                                        'Gardnerella_kenyensis',
                                        'Gardnerella_leopoldii_swidsinskii',
                                        'Gardnerella_massiliensis',
                                        'Gardnerella_piotii',
                                        'Gardnerella_vaginalis', 
                                        'Gardnerella_washingtoni',
                                        'Lactobacillus_crispatus',
                                        'Lactobacillus_gasseri',
                                        'Lactobacillus_iners',
                                        'Lactobacillus_jensenii',
                                        'Megasphaera_hutchinsoni', 
                                        'Megasphaera_lornae',
                                        'Mobiluncus_mulieris',
                                        'Prevotella_amnii',
                                        'Prevotella_bivia',
                                        'Prevotella_spNov3',
                                        'Prevotella_timonensis',
                                        'Sneathia_vaginalis',
                                        'Streptococcus_agalactiae',
                                        'Streptococcus_pyogenes',
                                        'Trichomonas_vaginalis',
                                        'other'))

# order by mgcst and characteristic taxon relative abundance within each
crisp_plot <- plot[plot$mgcst %in% 1:6,]
crisp_plot <- crisp_plot[!duplicated(crisp_plot$genomics_id),]
crisp_plot <- crisp_plot[order(crisp_plot$crisp, decreasing = T),]
crisp_plot <- crisp_plot[order(crisp_plot$mgcst),]
# crisp_plot should have 56 obs of 16 vars
gass <- plot[plot$mgcst %in% 7:8,]
gass <- gass[!duplicated(gass$genomics_id),]
gass <- gass[order(gass$gass, decreasing = T),]
gass <- gass[order(gass$mgcst),]
# gass should have 4 obs of 16 vars
iners_plot <- plot[plot$mgcst %in% 9:11,]
iners_plot <- iners_plot[!duplicated(iners_plot$genomics_id),]
iners_plot <- iners_plot[order(iners_plot$iners, decreasing = T),]
iners_plot <- iners_plot[order(iners_plot$mgcst),]
# iners_plot should have 177 obs of 16 vars
jens <- plot[plot$mgcst %in% 12:14,]
jens <- jens[!duplicated(jens$genomics_id),]
jens <- jens[order(jens$jens, decreasing = T),]
jens <- jens[order(jens$mgcst),]
# jens should have 4 obs of 16 vars
bif <- plot[plot$mgcst == 24,]
bif <- bif[!duplicated(bif$genomics_id),]
bif <- bif[order(bif$bif, decreasing = T),]
# bif should have 3 obs of 16 vars
lachno_plot <- plot[plot$mgcst %in% 16:17,]
lachno_plot <- lachno_plot[!duplicated(lachno_plot$genomics_id),]
lachno_plot <- lachno_plot[order(lachno_plot$lachno, decreasing = T),]
lachno_plot <- lachno_plot[order(lachno_plot$mgcst),]
# lachno_plot should have 123 obs of 16 vars
gard_plot <- plot[plot$mgcst %in% 18:23,]
gard_plot <- gard_plot[!duplicated(gard_plot$genomics_id),]
gard_plot <- gard_plot[order(gard_plot$gardnerella_genus, decreasing = T),]
gard_plot <- gard_plot[order(gard_plot$mgcst),]
# gard_plot should have 169 obs of 16 vars
other <- plot[plot$mgcst == 25,]
other <- other[!duplicated(other$genomics_id),]
other <- other[order(other$gardnerella_genus, decreasing = T),]
# other should have 8 obs of 16 vars

order <- rbind(crisp_plot, gass, iners_plot, jens, lachno_plot, gard_plot, bif, other)
# order should have 544 obs of 16 vars
order <- c(order$genomics_id[order$outcome_persist == 0], 
           'empty_1', 'empty_2', 'empty_3', 'empty_4', 'empty_5', 'empty_6',
           order$genomics_id[order$outcome_persist == 1])
plot$genomics_id <- factor(plot$genomics_id, levels = order)
plot <- plot[order(plot$genomics_id),]

# add empty spacer uniques
empty_1 <- c('empty_1', rep(NA, 14), 0)
empty_2 <- c('empty_2', rep(NA, 14), 0)
empty_3 <- c('empty_3', rep(NA, 14), 0)
empty_4 <- c('empty_4', rep(NA, 14), 0)
empty_5 <- c('empty_5', rep(NA, 14), 0)
empty_6 <- c('empty_6', rep(NA, 14), 0)
plot <- rbind(plot, empty_1, empty_2, empty_3, empty_4, empty_5, empty_6)
plot$ra <- as.numeric(plot$ra)
# plot should have 16870 obs of 16 vars

# define taxon and mgcst colors for stacked bar plots
colors <- c('#3bb16f', # Berryella_sp001552935 
            '#C2F6C2', # B. breve
            '#b31900', # lachnocurva
            '#9900ff', # e coli 
            '#0000cd', # f vag
            '#3B7B78', # Gardnerella
            '#225151', # Gardnerella_bivia
            'green', # Gardnerella_greenwoodii
            '#20b2aa', # Gardnerella_hutchinsoni
            '#73FCD6', # Gardnerella_kenyensis
            '#10DE4E', # Gardnerella_leopoldii_swidsinskii
            '#1C792B', # Gardnerella_massiliensis
            '#c1ffc1', # Gardnerella_piotii
            '#7ca386', # Gardnerella_vaginalis
            '#094717', # Gardnerella_washingtoni
            '#ff0000', # crisp
            '#7fff00', # gasseri
            '#ff8c00', # iners
            '#333333', # jensenii
            'dodgerblue', # hutchinsoni
            '#FDAA8B', # lornae
            '#f08080', # Mobiluncus_mulieris
            '#ac8fc7', # p amnii
            '#bfbfbf', # Prevotella_bivia
            '#FFD23F', # prev spnov
            '#f8fca9', # tim
            '#6963ff', # s vag
            '#ff738a', # strep agal
            '#ff66ff', # Streptococcus_pyogenes
            '#ffff00', # trich
            '#808080') # other

names(colors) <- c('Berryella_sp001552935',
                   'Bifidobacterium_breve',
                   'Ca_Lachnocurva_vaginae',
                   'Escherichia_coli', 
                   'Fannyhessea_vaginae',
                   'Gardnerella',
                   'Gardnerella_bivia', 
                   'Gardnerella_greenwoodii',
                   'Gardnerella_hutchinsoni',
                   'Gardnerella_kenyensis',
                   'Gardnerella_leopoldii_swidsinskii',
                   'Gardnerella_massiliensis',
                   'Gardnerella_piotii',
                   'Gardnerella_vaginalis', 
                   'Gardnerella_washingtoni',
                   'Lactobacillus_crispatus',
                   'Lactobacillus_gasseri',
                   'Lactobacillus_iners',
                   'Lactobacillus_jensenii',
                   'Megasphaera_hutchinsoni',
                   'Megasphaera_lornae',
                   'Mobiluncus_mulieris',
                   'Prevotella_amnii',
                   'Prevotella_bivia',
                   'Prevotella_spNov3',
                   'Prevotella_timonensis',
                   'Sneathia_vaginalis',
                   'Streptococcus_agalactiae',
                   'Streptococcus_pyogenes',
                   'Trichomonas_vaginalis',
                   'other')
colors <- colors[order(factor(names(colors), levels = rev(levels(plot$bug))))]
# colors should be 31 long

# define mgCST colors
mgcst_colors <- c('#FD2608', # 1
                  '#F44B5E', # 2
                  '#F07084', # 3
                  '#85C619', # 7
                  '#B4DB29', # 8
                  '#FC8602', # 9
                  '#ffa352', # 10
                  '#ffbf8a', # 11
                  '#FFFF00', # 12
                  '#3b7b78', # 16
                  '#94d0cc', # 17
                  '#2D319A', # 18
                  '#3D43A2', # 19
                  '#464DA6', # 20
                  '#686EB7', # 21
                  '#6E7DBB', # 22
                  '#879CC9', # 23
                  '#C2F6C2', # 24
                  'grey') # 25
names(mgcst_colors) <- levels(plot$mgcst[!is.na(plot$mgcst)])
# mgcst_colors should be 19 long



### plot with taxon legend only
stack_bar_tax <- ggplot(plot, aes(x = factor(genomics_id), y = ra)) +
  geom_bar(stat = 'identity', width = 1, aes(fill = fct_rev(bug))) +
  scale_fill_manual(values = colors,  
                    labels = c('Other',
                               expression(paste(italic('Trichomonas vaginalis'), '')),
                               expression(paste(italic('Streptococcus pyogenes'), '')),
                               expression(paste(italic('Streptococcus agalactiae'), '')),
                               expression(paste(italic('Sneathia vaginalis'), '')),
                               expression(paste(italic('Prevotella timonensis'), '')),
                               expression(paste(italic('Prevotella'), ' spNov3')),
                               expression(paste(italic('Prevotella bivia'), '')),
                               expression(paste(italic('Prevotella amnii'), '')),
                               expression(paste(italic('Mobiluncus mulieris'), '')),
                               expression(paste(italic('Megasphaera lornae'), '')),
                               expression(paste(italic('Megasphaera hutchinsoni'), '')),
                               expression(paste(italic('Lactobacillus jensenii'), '')),
                               expression(paste(italic('Lactobacillus iners'), '')),
                               expression(paste(italic('Lactobacillus gasseri'), '')),
                               expression(paste(italic('Lactobacillus crispatus'), '')),
                               expression(paste(italic('G. washingtoni'), '')),
                               expression(paste(italic('G. vaginalis'), '')),
                               expression(paste(italic('G. piotii'), '')),
                               expression(paste(italic('G. massiliensis'), '')),
                               expression(paste(italic('G. leopoldii'), ' subsp. ', italic('swidsinskii'), '')),
                               expression(paste(italic('G. kenyensis'), '')),
                               expression(paste(italic('G. hutchinsoni'), '')),
                               expression(paste(italic('G. greenwoodii'), '')),
                               expression(paste(italic('G. bivia'), '')),
                               expression(paste(italic('Gardnerella'), '')),
                               expression(paste(italic('Fannyhessea vaginae'), '')),
                               expression(paste(italic('Escherichia coli'), '')),
                               expression(paste('"', italic('Ca.'), ' Lachnocurva vaginae"')),
                               expression(paste(italic('Bifidobacterium breve'), '')),
                               expression(paste(italic('Berryella'), ' sp001552935')),
                               expression(paste(italic('Amygdalobacter indicium'), ''))),
                    'Taxon', na.translate = F) +
  guides(fill = guide_legend(reverse = T, ncol = 2)) +
  scale_x_discrete(labels = NULL) +
  scale_y_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00)) +
  labs(x='', y = 'Taxon relative abundance') +
  theme_minimal(base_size = 7) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.key.size = unit(0.65, 'char'),
        legend.key = element_rect(color = 'white', linewidth = 1),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())
# stack_bar_tax

# pull taxon legend for patchworking
legend_tax <- as_ggplot(get_legend(stack_bar_tax))



### plot with dom legend only
stack_bar_dom <- ggplot(plot, aes(x = factor(genomics_id), y = ra)) +
  geom_tile(plot, mapping = aes(x = factor(genomics_id), y = 1.19, fill = mgcst, height = 0.025)) +
  scale_fill_manual('mgCST', 
                    values = mgcst_colors,
                    na.translate = F) +
  guides(fill = guide_legend(ncol = 3)) +
  scale_x_discrete(labels = NULL) +
  scale_y_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00)) +
  labs(x='', y = 'Taxon relative abundance') +
  theme_minimal(base_size = 7) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.key.size = unit(0.65, 'char'),
        legend.key = element_rect(color = 'white', linewidth = 1),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())
# stack_bar_dom

# pull taxon legend for patchworking
legend_dom <- as_ggplot(get_legend(stack_bar_dom))



### plot with MG legend only
stack_bar_MG <- ggplot(plot, aes(x = factor(genomics_id), y = ra)) +
  geom_tile(plot, mapping = aes(x = factor(genomics_id), y = 1.03, fill = factor(tv_hologic, levels = c(1, 0)), height = 0.025)) +
  scale_fill_manual('Co-infections', 
                    values = c('red',
                               'black'), 
                    labels = c('Yes', 'No'),
                    na.translate = F) +
  scale_x_discrete(labels = NULL) +
  scale_y_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00)) +
  labs(x='', y = 'Taxon relative abundance') +
  theme_minimal(base_size = 7) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.key.size = unit(0.65, 'char'),
        legend.key = element_rect(color = 'white', linewidth = 1),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())
# stack_bar_MG

# pull taxon legend for patchworking
legend_MG <- as_ggplot(get_legend(stack_bar_MG))



### plot with no legends
stack_bar_no <- ggplot(plot, aes(x = factor(genomics_id), y = ra)) +
  geom_bar(stat = 'identity', width = 1.01, aes(fill = fct_rev(bug), color = fct_rev(bug)),
           show.legend = F) +
  scale_fill_manual(values = colors,
                    na.translate = F) +
  scale_color_manual(values = colors,
                     na.translate = F) +
  guides(fill = guide_legend(reverse = T)) +
  new_scale('fill') +
  geom_tile(plot, mapping = aes(x = factor(genomics_id), y = 1.03, fill = factor(tv_hologic, levels = c(1, 0)), height = 0.025),
            show.legend = F) +
  scale_fill_manual(values = c('red',
                               'black'), 
                    na.translate = F) +
  new_scale('fill') +
  geom_tile(plot, mapping = aes(x = factor(genomics_id), y = 1.07, fill = factor(gc_hologic, levels = c(1, 0)), height = 0.025),
            show.legend = F) +
  scale_fill_manual(values = c('red',
                               'black'), 
                    na.translate = F) +
  new_scale('fill') +
  geom_tile(plot, mapping = aes(x = factor(genomics_id), y = 1.11, fill = factor(mg_hologic, levels = c(1, 0)), height = 0.025),
            show.legend = F) +
  scale_fill_manual(values = c('red',
                               'black'), 
                    na.translate = F) +
  new_scale('fill') +
  geom_tile(plot, mapping = aes(x = factor(genomics_id), y = 1.15, fill = factor(cspp_hologic, levels = c(1, 0)), height = 0.025),
            show.legend = F) +
  scale_fill_manual(values = c('red',
                               'black'), 
                    na.translate = F) +
  new_scale('fill') +
  geom_tile(plot, mapping = aes(x = factor(genomics_id), y = 1.19, fill = mgcst, height = 0.025),
            show.legend = F) +
  scale_fill_manual(values = mgcst_colors,
                    na.translate = F) +
  guides(fill = guide_legend(ncol = 1)) +
  annotate(geom = 'text', x = 139, y = 1.235, hjust = 0.5,
           label = 'Clearance index visits', color = 'black', size = 3, fontface = 'bold') +
  annotate(geom = 'text', x = 420, y = 1.235, hjust = 0.5,
           label = 'Persistence index visits', color = 'black', size = 3, fontface = 'bold') +
  annotate(geom = 'text', x = 561, y = 1.19, hjust = 0,
           label = 'mgCST', color = 'black', size = 2.5) +
  annotate(geom = 'text', x = 561, y = 1.03, hjust = 0,
           label = 'TV', color = 'black', size = 2.5) +
  annotate(geom = 'text', x = 561, y = 1.07, hjust = 0,
           label = 'NG', color = 'black', size = 2.5) +
  annotate(geom = 'text', x = 561, y = 1.11, hjust = 0,
           label = 'MG', color = 'black', size = 2.5) +
  annotate(geom = 'text', x = 561, y = 1.15, hjust = 0,
           label = 'Candida', color = 'black', size = 2.5, fontface = 'italic') +
  annotate(geom = 'text', x = 610, y = 1.15, hjust = 0,
           label = '', color = 'black', size = 2.5, fontface = 'italic') +
  scale_x_discrete(labels = NULL) +
  xlab('') +
  scale_y_continuous(breaks = c(0.00, 0.25, 0.50, 0.75, 1.00)) +
  ylab('Taxon relative abundance') +
  theme_minimal(base_size = 7) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = unit(c(-0.3, 0.05, -0.6, 0.05), 'cm'),
        legend.key.size = unit(0.75, 'char'), legend.spacing.y = unit(1, 'line'),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())
# stack_bar_no



### patchwork together legends and plot
### commented out because takes a while to generate
# (stack_bar_patch <- (stack_bar_no | 
#                        legend_dom |
#                        legend_MG |
#                        legend_tax)) +
#   plot_layout(design = c(area(1, 1, 165, 218), # stacked bar and tiles
#                          area(30, 280, 30, 280), # mgcst legend
#                          area(37, 235, 37, 235), # co-infection legend
#                          area(107, 205, 107, 315))) # taxon legend
# dimensions 7.5 x 3.75






##################################################################################################
### summary stats PER INDEX VISIT, overall and by persistence vs clearance -- stats in table 1 ###
##################################################################################################

tab1(index$outcome_persist)
length(unique(index$subject_id))



### summary data on events per participant

length(unique(index$subject_id[index$outcome_persist == 0]))
length(unique(index$subject_id[index$outcome_persist == 1]))

ids_clear <- as.data.frame(unlist(tab1(index$subject_id[index$outcome_persist == 0])[[2]]))
ids_clear <- ids_clear[1:(nrow(ids_clear) - 1), 1]
summary(ids_clear)

ids_per <- as.data.frame(unlist(tab1(index$subject_id[index$outcome_persist == 1])[[2]]))
ids_per <- ids_per[1:(nrow(ids_per) - 1), 1]
summary(ids_per)

ids <- aggregate(data.frame(count = index$subject_id), list(value = index$subject_id), length)
tab1(ids$count)

length(unique(index$subject_id[index$subject_id %in% index$subject_id[index$outcome_persist == 0] & index$subject_id %in% index$subject_id[index$outcome_persist == 1]]))
length(unique(index$subject_id[index$subject_id %in% index$subject_id[index$outcome_persist == 0] & index$subject_id %!in% index$subject_id[index$outcome_persist == 1]]))
length(unique(index$subject_id[index$subject_id %!in% index$subject_id[index$outcome_persist == 0] & index$subject_id %in% index$subject_id[index$outcome_persist == 1]]))



### other metadata summary

summary(index$age[!is.na(index$outcome_persist) & index$outcome_persist == 1])
summary(index$age[!is.na(index$outcome_persist) & index$outcome_persist == 0])

CrossTable(index$age_bin, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
# 0 == >=25, 1 == <25

CrossTable(index$race, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
# 1 == black, 2 == white, 6 == bi/multi racial

CrossTable(index$ch_dz_baseline, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$ch_dz_baseline), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

CrossTable(index$gc_hologic, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$gc_hologic), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$tv_hologic, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$tv_hologic), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$cspp_hologic, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$cspp_hologic), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$mg_hologic, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$mg_hologic), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

CrossTable(index$hormonal_no_iud, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$hormonal_no_iud), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$iud, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$iud), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$any_condom, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$any_condom), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$tubal, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$tubal), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$bc_nonhorm_noncon_nontub, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$bc_nonhorm_noncon_nontub), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$bc_none, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$bc_none), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

CrossTable(index$sex_weekly, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$sex_weekly), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

CrossTable(index$sex_part_cat, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$sex_part_cat), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$condom30_any_never, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$condom30_any_never), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
# 0 == no sex
# 1 == any condom use
# 2 == never
CrossTable(index$lub_vag_all, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$lub_vag_all), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
# 0 == no sex
# 1 == never lube
# 2 == any lube

CrossTable(index$douche_bin, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$douche_bin), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$any_smoke, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$any_smoke), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$drink6_bin, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$drink6_bin), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

CrossTable(index$bv_cat, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$bv_cat), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$metro_v, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$metro_v), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

summary(index$ph[!is.na(index$outcome_persist) & index$outcome_persist == 1])
summary(index$ph[!is.na(index$outcome_persist) & index$outcome_persist == 0])
CrossTable(index$ph_gt_45, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$ph_gt_45), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

sum(index$dla_avg[index$outcome_persist == 1] == min(index$dla_avg, na.rm = T), na.rm = T)
sum(index$dla_avg[index$outcome_persist == 0] == min(index$dla_avg, na.rm = T), na.rm = T)
summary(index$dla_avg[index$outcome_persist == 1 & !is.na(index$dla_avg) & index$dla_avg > min(index$dla_avg, na.rm = T)])
summary(index$dla_avg[index$outcome_persist == 0 & !is.na(index$dla_avg) & index$dla_avg > min(index$dla_avg, na.rm = T)])
CrossTable(index$dla_avg_lt_06, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$dla_avg_lt_06), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

sum(index$lla_avg[index$outcome_persist == 1] == min(index$lla_avg, na.rm = T), na.rm = T)
sum(index$lla_avg[index$outcome_persist == 0] == min(index$lla_avg, na.rm = T), na.rm = T)
summary(index$lla_avg[index$outcome_persist == 1 & !is.na(index$lla_avg) & index$lla_avg > min(index$lla_avg, na.rm = T)])
summary(index$lla_avg[index$outcome_persist == 0 & !is.na(index$lla_avg) & index$lla_avg > min(index$lla_avg, na.rm = T)])
CrossTable(index$lla_avg_lt_122, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$lla_avg_lt_122), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)

CrossTable(index$mgcst, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$mgcst), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(index$sub_cst, index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)
CrossTable(is.na(index$sub_cst), index$outcome_persist, prop.chisq = F, prop.r = F, prop.t = F)






##########################
### univariable models ###
##########################

### create function to get CI from gee

confint.geeglm <- function(object, parm, level = 0.95, ...) {
  cc <- coef(summary(object))
  mult <- qnorm((1 + level) / 2)
  citab <- with(as.data.frame(cc),
                cbind(lwr = Estimate - mult * Std.err,
                      upr = Estimate + mult * Std.err))
  rownames(citab) <- rownames(cc)
  citab[parm,]
}



### binary age
uni_age <- geeglm(outcome_persist ~ age_bin, id = gee_id, data = index, family = 'binomial', corstr = 'exchangeable')
summary(uni_age)
uni_age_est <- cbind(Est = coef(uni_age), 
                     LL = confint.geeglm(uni_age), 
                     UL = confint.geeglm(uni_age))
uni_age_or <- round(exp(uni_age_est), 2)



### hormonal_no_iud
uni_hormonal <- geeglm(outcome_persist ~ hormonal_no_iud, id = gee_id, data = index[!is.na(index$hormonal_no_iud),], family = 'binomial', corstr = 'exchangeable')
summary(uni_hormonal)
uni_hormonal_est <- cbind(Est = coef(uni_hormonal), 
                          LL = confint.geeglm(uni_hormonal), 
                          UL = confint.geeglm(uni_hormonal))
uni_hormonal_or <- round(exp(uni_hormonal_est), 2)



### any_smoke
uni_smoke <- geeglm(outcome_persist ~ any_smoke, id = gee_id, data = index[!is.na(index$any_smoke),], family = 'binomial', corstr = 'exchangeable')
summary(uni_smoke)
uni_smoke_est <- cbind(Est = coef(uni_smoke), 
                       LL = confint.geeglm(uni_smoke), 
                       UL = confint.geeglm(uni_smoke))
uni_smoke_or <- round(exp(uni_smoke_est), 2)



### drink6_bin
uni_drink_bin <- geeglm(outcome_persist ~ drink6_bin, id = gee_id, data = index[!is.na(index$drink6_bin),], family = 'binomial', corstr = 'exchangeable')
summary(uni_drink_bin)
uni_drink_bin_est <- cbind(Est = coef(uni_drink_bin), 
                           LL = confint.geeglm(uni_drink_bin), 
                           UL = confint.geeglm(uni_drink_bin))
uni_drink_bin_or <- round(exp(uni_drink_bin_est), 2)



### sex_weekly
uni_sex <- geeglm(outcome_persist ~ sex_weekly, id = gee_id, data = index[!is.na(index$sex_weekly),], family = 'binomial', corstr = 'exchangeable')
summary(uni_sex)
uni_sex_est <- cbind(Est = coef(uni_sex), 
                     LL = confint.geeglm(uni_sex), 
                     UL = confint.geeglm(uni_sex))
uni_sex_or <- round(exp(uni_sex_est), 2)



### lub_vag_all
uni_lub <- geeglm(outcome_persist ~ factor(lub_vag_all, levels = c(0, 2, 1)), id = gee_id, data = index[!is.na(index$lub_vag_all),], family = 'binomial', corstr = 'exchangeable')
summary(uni_lub)
uni_lub_est <- cbind(Est = coef(uni_lub), 
                     LL = confint.geeglm(uni_lub), 
                     UL = confint.geeglm(uni_lub))
uni_lub_or <- round(exp(uni_lub_est), 2)



### sex_part_cat
uni_part_cat <- geeglm(outcome_persist ~ sex_part_cat, id = gee_id, data = index[!is.na(index$sex_part_cat),], family = 'binomial', corstr = 'exchangeable')
summary(uni_part_cat)
uni_part_cat_est <- cbind(Est = coef(uni_part_cat), 
                          LL = confint.geeglm(uni_part_cat), 
                          UL = confint.geeglm(uni_part_cat))
uni_part_cat_or <- round(exp(uni_part_cat_est), 2)



### condom30_any_never
uni_condom_any <- geeglm(outcome_persist ~ condom30_any_never, id = gee_id, data = index[!is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(uni_condom_any)
uni_condom_any_est <- cbind(Est = coef(uni_condom_any), 
                            LL = confint.geeglm(uni_condom_any), 
                            UL = confint.geeglm(uni_condom_any))
uni_condom_any_or <- round(exp(uni_condom_any_est), 2)



### douche_bin
uni_douche_bin <- geeglm(outcome_persist ~ factor(douche_bin), id = gee_id, data = index[!is.na(index$douche_bin),], family = 'binomial', corstr = 'exchangeable')
summary(uni_douche_bin)
uni_douche_bin_est <- cbind(Est = coef(uni_douche_bin), 
                            LL = confint.geeglm(uni_douche_bin), 
                            UL = confint.geeglm(uni_douche_bin))
uni_douche_bin_or <- round(exp(uni_douche_bin_est), 2)



### ch_dz_baseline
uni_dz <- geeglm(outcome_persist ~ ch_dz_baseline, id = gee_id, data = index[!is.na(index$ch_dz_baseline),], family = 'binomial', corstr = 'exchangeable')
summary(uni_dz)
uni_dz_est <- cbind(Est = coef(uni_dz), 
                    LL = confint.geeglm(uni_dz), 
                    UL = confint.geeglm(uni_dz))
uni_dz_or <- round(exp(uni_dz_est), 2)



### metro_v
uni_tx <- geeglm(outcome_persist ~ metro_v, id = gee_id, data = index[!is.na(index$metro_v),], family = 'binomial', corstr = 'exchangeable')
summary(uni_tx)
uni_tx_est <- cbind(Est = coef(uni_tx), 
                    LL = confint.geeglm(uni_tx), 
                    UL = confint.geeglm(uni_tx))
uni_tx_or <- round(exp(uni_tx_est), 2)






################################################################
### BV, lactic acid, CST, mgCST, and pH multivariable models ###
################################################################

### Nugent BV
bv_adj <- geeglm(outcome_persist ~ bv_by_nugent + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$bv_by_nugent) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(bv_adj)
(bv_adj_est <- cbind(Est = coef(bv_adj), 
                     LL = confint.geeglm(bv_adj), 
                     UL = confint.geeglm(bv_adj)))
(bv_adj_or <- round(exp(bv_adj_est), 2))



### CST
cst_adj <- geeglm(outcome_persist ~ cst_model + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$cst_model) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(cst_adj)
(cst_adj_est <- cbind(Est = coef(cst_adj), 
                      LL = confint.geeglm(cst_adj), 
                      UL = confint.geeglm(cst_adj)))
(cst_adj_or <- round(exp(cst_adj_est), 2))



### mgCST
mgcst_adj <- geeglm(outcome_persist ~ mgcst_cat + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$mgcst_cat) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(mgcst_adj)
(mgcst_adj_est <- cbind(Est = coef(mgcst_adj), 
                        LL = confint.geeglm(mgcst_adj), 
                        UL = confint.geeglm(mgcst_adj)))
(mgcst_adj_or <- round(exp(mgcst_adj_est), 2))



### High pH
ph_adj <- geeglm(outcome_persist ~ ph_gt_45 + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$ph_gt_45) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(ph_adj)
(ph_adj_est <- cbind(Est = coef(ph_adj), 
                     LL = confint.geeglm(ph_adj), 
                     UL = confint.geeglm(ph_adj)))
(ph_adj_or <- round(exp(ph_adj_est), 2))



### Low D-LA
dla_adj <- geeglm(outcome_persist ~ dla_avg_lt_06 + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$dla_avg_lt_06) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(dla_adj)
(dla_adj_est <- cbind(Est = coef(dla_adj), 
                      LL = confint.geeglm(dla_adj), 
                      UL = confint.geeglm(dla_adj)))
(dla_adj_or <- round(exp(dla_adj_est), 2))



### Low L-LA
lla_adj <- geeglm(outcome_persist ~ lla_avg_lt_122 + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$lla_avg_lt_122) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(lla_adj)
(lla_adj_est <- cbind(Est = coef(lla_adj), 
                      LL = confint.geeglm(lla_adj), 
                      UL = confint.geeglm(lla_adj)))
(lla_adj_or <- round(exp(lla_adj_est), 2))



### sensitivity analysis restricted to mgCST 25 and assignments to mgCSTs 1-24 with theya yc > 0.1
sens_mgcst_adj <- geeglm(outcome_persist ~ mgcst_cat + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$mgcst_cat) & !is.na(index$condom30_any_never) & (index$mgcst == 25 | index$mgcst_theta_yc > 0.1),], family = 'binomial', corstr = 'exchangeable')
summary(sens_mgcst_adj)
(sens_mgcst_adj_est <- cbind(Est = coef(sens_mgcst_adj), 
                        LL = confint.geeglm(sens_mgcst_adj), 
                        UL = confint.geeglm(sens_mgcst_adj)))
(sens_mgcst_adj_or <- round(exp(sens_mgcst_adj_est), 2))



### sensitivity analysis re-defining high pH as >5
sens_ph_adj <- geeglm(outcome_persist ~ ph_gt_5 + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$ph_gt_5) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(sens_ph_adj)
(sens_ph_adj_est <- cbind(Est = coef(sens_ph_adj), 
                     LL = confint.geeglm(sens_ph_adj), 
                     UL = confint.geeglm(sens_ph_adj)))
(sens_ph_adj_or <- round(exp(sens_ph_adj_est), 2))






#########################################
### co-infection multivariable models ###
#########################################

### Candida
cspp_adj <- geeglm(outcome_persist ~ cspp_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$cspp_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(cspp_adj)
(cspp_adj_est <- cbind(Est = coef(cspp_adj), 
                       LL = confint.geeglm(cspp_adj), 
                       UL = confint.geeglm(cspp_adj)))
(cspp_adj_or <- round(exp(cspp_adj_est), 2))



### MG
mg_adj <- geeglm(outcome_persist ~ mg_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$mg_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(mg_adj)
(mg_adj_est <- cbind(Est = coef(mg_adj), 
                     LL = confint.geeglm(mg_adj), 
                     UL = confint.geeglm(mg_adj)))
(mg_adj_or <- round(exp(mg_adj_est), 2))



### NG
ng_adj <- geeglm(outcome_persist ~ gc_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$gc_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(ng_adj)
(ng_adj_est <- cbind(Est = coef(ng_adj), 
                     LL = confint.geeglm(ng_adj), 
                     UL = confint.geeglm(ng_adj)))
(ng_adj_or <- round(exp(ng_adj_est), 2))



### TV
tv_adj <- geeglm(outcome_persist ~ tv_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$tv_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(tv_adj)
(tv_adj_est <- cbind(Est = coef(tv_adj), 
                     LL = confint.geeglm(tv_adj), 
                     UL = confint.geeglm(tv_adj)))
(tv_adj_or <- round(exp(tv_adj_est), 2))






#########################################################################################
### co-infection multivariable models additionally adjusted for multiple co-infection ###
#########################################################################################

### code adjustment variables

index$cspp_plus <- 0
index$cspp_plus[index$cspp_hologic == 1 & (index$mg_hologic == 1 | index$gc_hologic == 1 | index$tv_hologic == 1)] <- 1
index$mg_plus <- 0
index$mg_plus[index$mg_hologic == 1 & (index$cspp_hologic == 1 | index$gc_hologic == 1 | index$tv_hologic == 1)] <- 1
index$gc_plus <- 0
index$gc_plus[index$gc_hologic == 1 & (index$mg_hologic == 1 | index$cspp_hologic == 1 | index$tv_hologic == 1)] <- 1
index$tv_plus <- 0
index$tv_plus[index$tv_hologic == 1 & (index$mg_hologic == 1 | index$gc_hologic == 1 | index$cspp_hologic == 1)] <- 1
# index should have 549 obs of 1356 vars



### Candida
cspp_adj_2 <- geeglm(outcome_persist ~ cspp_hologic + age_bin + metro_v + condom30_any_never + cspp_plus, id = gee_id, data = index[!is.na(index$cspp_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(cspp_adj_2)
(cspp_adj_2_est <- cbind(Est = coef(cspp_adj_2), 
                       LL = confint.geeglm(cspp_adj_2), 
                       UL = confint.geeglm(cspp_adj_2)))
(cspp_adj_2_or <- round(exp(cspp_adj_2_est), 2))



### MG
mg_adj_2 <- geeglm(outcome_persist ~ mg_hologic + age_bin + metro_v + condom30_any_never + mg_plus, id = gee_id, data = index[!is.na(index$mg_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(mg_adj_2)
(mg_adj_2_est <- cbind(Est = coef(mg_adj_2), 
                     LL = confint.geeglm(mg_adj_2), 
                     UL = confint.geeglm(mg_adj_2)))
(mg_adj_2_or <- round(exp(mg_adj_2_est), 2))



### NG
ng_adj_2 <- geeglm(outcome_persist ~ gc_hologic + age_bin + metro_v + condom30_any_never + gc_plus, id = gee_id, data = index[!is.na(index$gc_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(ng_adj_2)
(ng_adj_2_est <- cbind(Est = coef(ng_adj_2), 
                     LL = confint.geeglm(ng_adj_2), 
                     UL = confint.geeglm(ng_adj_2)))
(ng_adj_2_or <- round(exp(ng_adj_2_est), 2))



### TV
tv_adj_2 <- geeglm(outcome_persist ~ tv_hologic + age_bin + metro_v + condom30_any_never + tv_plus, id = gee_id, data = index[!is.na(index$tv_hologic) & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(tv_adj_2)
(tv_adj_2_est <- cbind(Est = coef(tv_adj_2), 
                     LL = confint.geeglm(tv_adj_2), 
                     UL = confint.geeglm(tv_adj_2)))
(tv_adj_2_or <- round(exp(tv_adj_2_est), 2))






############################################
### mgCST-stratified co-infection models ###
############################################

### code stratification variable

# three-level stratification variable with levels:
# D-LA-producing Lactobacillus-dominated mgCST (1-8, 12-15)
# L. iners-dominated mgCST (9-11)
# non-Lactobacillus-dominated mgCST (16-25)

index$mgcst_dom <- NA
index$mgcst_dom[!is.na(index$mgcst) & index$mgcst %in% c(1:8, 12:15)] <- 'D-LA'
index$mgcst_dom[!is.na(index$mgcst) & index$mgcst %in% c(9:11)] <- 'iners'
index$mgcst_dom[!is.na(index$mgcst) & index$mgcst %in% c(16:25)] <- 'non-lacto'
CrossTable(index$mgcst, index$mgcst_dom, prop.r = F, prop.c = F, prop.chisq = F, prop.t = F)
# index should have 549 obs of 1357 vars



### adjusted co-infection models with stratification by mgcst_dom

# Candida, restricted to D-LA-producing Lactobacillus-dominated mgCSTs
dla_cspp_adj <- geeglm(outcome_persist ~ cspp_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$cspp_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'D-LA' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(dla_cspp_adj)
(dla_cspp_adj_est <- cbind(Est = coef(dla_cspp_adj), 
                           LL = confint.geeglm(dla_cspp_adj), 
                           UL = confint.geeglm(dla_cspp_adj)))
(dla_cspp_adj_or <- round(exp(dla_cspp_adj_est), 2))

# Candida, restricted to iners-dominated mgCSTs
iners_cspp_adj <- geeglm(outcome_persist ~ cspp_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$cspp_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'iners' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(iners_cspp_adj)
(iners_cspp_adj_est <- cbind(Est = coef(iners_cspp_adj), 
                             LL = confint.geeglm(iners_cspp_adj), 
                             UL = confint.geeglm(iners_cspp_adj)))
(iners_cspp_adj_or <- round(exp(iners_cspp_adj_est), 2))

# Candida, restricted to non-Lactobacillus-dominated mgCSTs
nld_cspp_adj <- geeglm(outcome_persist ~ cspp_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$cspp_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'non-lacto' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(nld_cspp_adj)
(nld_cspp_adj_est <- cbind(Est = coef(nld_cspp_adj), 
                           LL = confint.geeglm(nld_cspp_adj), 
                           UL = confint.geeglm(nld_cspp_adj)))
(nld_cspp_adj_or <- round(exp(nld_cspp_adj_est), 2))

# MG, restricted to D-LA-producing Lactobacillus-dominated mgCSTs
dla_mg_adj <- geeglm(outcome_persist ~ mg_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$mg_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'D-LA' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(dla_mg_adj)
(dla_mg_adj_est <- cbind(Est = coef(dla_mg_adj), 
                           LL = confint.geeglm(dla_mg_adj), 
                           UL = confint.geeglm(dla_mg_adj)))
(dla_mg_adj_or <- round(exp(dla_mg_adj_est), 2))

# MG, restricted to L. iners-dominated mgCSTs
iners_mg_adj <- geeglm(outcome_persist ~ mg_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$mg_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'iners' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(iners_mg_adj)
(iners_mg_adj_est <- cbind(Est = coef(iners_mg_adj), 
                             LL = confint.geeglm(iners_mg_adj), 
                             UL = confint.geeglm(iners_mg_adj)))
(iners_mg_adj_or <- round(exp(iners_mg_adj_est), 2))

# MG, restricted to non-Lactobacillus-dominated mgCSTs
nld_mg_adj <- geeglm(outcome_persist ~ mg_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$mg_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'non-lacto' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(nld_mg_adj)
(nld_mg_adj_est <- cbind(Est = coef(nld_mg_adj), 
                         LL = confint.geeglm(nld_mg_adj), 
                         UL = confint.geeglm(nld_mg_adj)))
(nld_mg_adj_or <- round(exp(nld_mg_adj_est), 2))

# NG, restricted to D-LA-producing Lactobacillus-dominated mgCSTs
dla_ng_adj <- geeglm(outcome_persist ~ gc_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$gc_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'D-LA' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(dla_ng_adj)
(dla_ng_adj_est <- cbind(Est = coef(dla_ng_adj), 
                           LL = confint.geeglm(dla_ng_adj), 
                           UL = confint.geeglm(dla_ng_adj)))
(dla_ng_adj_or <- round(exp(dla_ng_adj_est), 2))

# NG, restricted to iners-dominated mgCSTs
iners_ng_adj <- geeglm(outcome_persist ~ gc_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$gc_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'iners' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(iners_ng_adj)
(iners_ng_adj_est <- cbind(Est = coef(iners_ng_adj), 
                             LL = confint.geeglm(iners_ng_adj), 
                             UL = confint.geeglm(iners_ng_adj)))
(iners_ng_adj_or <- round(exp(iners_ng_adj_est), 2))

# NG, restricted to non-Lactobacillus-dominated mgCSTs
nld_ng_adj <- geeglm(outcome_persist ~ gc_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$gc_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'non-lacto' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(nld_ng_adj)
(nld_ng_adj_est <- cbind(Est = coef(nld_ng_adj), 
                         LL = confint.geeglm(nld_ng_adj), 
                         UL = confint.geeglm(nld_ng_adj)))
(nld_ng_adj_or <- round(exp(nld_ng_adj_est), 2))

# TV, restricted to D-LA-producing Lactobacillus-dominated mgCSTs
dla_tv_adj <- geeglm(outcome_persist ~ tv_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$tv_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'D-LA' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(dla_tv_adj)
(dla_tv_adj_est <- cbind(Est = coef(dla_tv_adj), 
                           LL = confint.geeglm(dla_tv_adj), 
                           UL = confint.geeglm(dla_tv_adj)))
(dla_tv_adj_or <- round(exp(dla_tv_adj_est), 2))

# TV, restricted to iners-dominated mgCSTs
iners_tv_adj <- geeglm(outcome_persist ~ tv_hologic + age_bin + condom30_any_never, id = gee_id, data = index[!is.na(index$tv_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'iners' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(iners_tv_adj)
(iners_tv_adj_est <- cbind(Est = coef(iners_tv_adj), 
                             LL = confint.geeglm(iners_tv_adj), 
                             UL = confint.geeglm(iners_tv_adj)))
(iners_tv_adj_or <- round(exp(iners_tv_adj_est), 2))

# TV, restricted to non-Lactobacillus-dominated mgCSTs
nld_tv_adj <- geeglm(outcome_persist ~ tv_hologic + age_bin + metro_v + condom30_any_never, id = gee_id, data = index[!is.na(index$tv_hologic) & !is.na(index$mgcst_dom) & index$mgcst_dom == 'non-lacto' & !is.na(index$condom30_any_never),], family = 'binomial', corstr = 'exchangeable')
summary(nld_tv_adj)
(nld_tv_adj_est <- cbind(Est = coef(nld_tv_adj), 
                         LL = confint.geeglm(nld_tv_adj), 
                         UL = confint.geeglm(nld_tv_adj)))
(nld_tv_adj_or <- round(exp(nld_tv_adj_est), 2))






##########################################################################################
### forest plot of demographic, behavior exposure univariable associations -- figure 2 ###
##########################################################################################

uni_exp <- c('Age <25', '',
             'Tobacco smoking', '',
             'Alcohol drinking', '',
             'Hormonal contraception', '',
             'Vaginal sex at least weekly', '',
             'Sexual partners:   0', '                             1', '                             2+', '',
             'Condom use:    No sex', '                          Any use', '                          No use', '',
             'Lubricant use:   No sex', '                          Any use', '                          No use', '',
             'Douching', '',
             'CT history at enrollment', '',
             'Prescribed oral metronidazole')

uni_n_exp <- c(paste0(sum(index$age_bin == 1, na.rm = T), ' / ', sum(index$age_bin == 0, na.rm = T)), 
               NA,
               paste0(sum(index$any_smoke == 1, na.rm = T), ' / ', sum(index$any_smoke == 0, na.rm = T)), 
               NA,
               paste0(sum(index$drink6_bin == 1, na.rm = T),  ' / ', sum(index$drink6_bin == 0, na.rm = T)), 
               NA,
               paste0(sum(index$hormonal_no_iud == 1, na.rm = T), ' / ', sum(index$hormonal_no_iud == 0, na.rm = T)), 
               NA,
               paste0(sum(index$sex_weekly == 1, na.rm = T),  ' / ', sum(index$sex_weekly == 0, na.rm = T)), 
               NA,
               sum(index$sex_part_cat == 0, na.rm = T),
               sum(index$sex_part_cat == 1, na.rm = T), 
               sum(index$sex_part_cat == 2, na.rm = T), 
               NA,
               sum(index$condom30_any_never == 0, na.rm = T), 
               sum(index$condom30_any_never == 1, na.rm = T), 
               sum(index$condom30_any_never == 2, na.rm = T), 
               NA,
               sum(index$lub_vag_all == 0, na.rm = T), 
               sum(index$lub_vag_all == 2, na.rm = T), 
               sum(index$lub_vag_all == 1, na.rm = T), 
               NA,
               paste0(sum(index$douche_bin == 1, na.rm = T), ' / ', sum(index$douche_bin == 0, na.rm = T)), 
               NA,
               paste0(sum(index$ch_dz_baseline == 1, na.rm = T), ' / ', sum(index$ch_dz_baseline == 0, na.rm = T)), 
               NA,
               paste0(sum(index$metro_v == 1, na.rm = T),  ' / ', sum(index$metro_v == 0, na.rm = T)))

uni_n_clear_per <- c(paste0(sum(index$outcome_persist[!is.na(index$age_bin)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$age_bin)] == 1)),
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$any_smoke)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$any_smoke)] == 1)),
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$drink6_bin)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$drink6_bin)] == 1)),
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$hormonal_no_iud)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$hormonal_no_iud)] == 1)),
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$sex_weekly)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$sex_weekly)] == 1)),
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$sex_part_cat)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$sex_part_cat)] == 1)),
                     NA,
                     NA,
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never)] == 1)),
                     NA,
                     NA,
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$lub_vag_all)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$lub_vag_all)] == 1)),
                     NA,
                     NA,
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$douche_bin)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$douche_bin)] == 1)),
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$ch_dz_baseline)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$ch_dz_baseline)] == 1)),
                     NA,
                     paste0(sum(index$outcome_persist[!is.na(index$metro_v)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$metro_v)] == 1)))

uni_n_mod <- c(length(summary(uni_age)[[5]]), NA, 
               length(summary(uni_smoke)[[5]]), NA, 
               length(summary(uni_drink_bin)[[5]]), NA, 
               length(summary(uni_hormonal)[[5]]), NA, 
               length(summary(uni_sex)[[5]]), NA, 
               length(summary(uni_part_cat)[[5]]),  NA, NA, NA,
               length(summary(uni_condom_any)[[5]]), NA, NA, NA,
               length(summary(uni_lub)[[5]]), NA, NA, NA,
               length(summary(uni_douche_bin)[[5]]), NA, 
               length(summary(uni_dz)[[5]]), NA, 
               length(summary(uni_tx)[[5]]))

uni_estim <- c(uni_age_or[2, 1], 0, 
               uni_smoke_or[2, 1], 0, 
               uni_drink_bin_or[2, 1], 0, 
               uni_hormonal_or[2, 1], 0, 
               uni_sex_or[2, 1], 0, 
               1, uni_part_cat_or[2, 1], uni_part_cat_or[3, 1], 0,
               1, uni_condom_any_or[2, 1], uni_condom_any_or[3, 1], 0,
               1, uni_lub_or[2, 1], uni_lub_or[3, 1], 0,
               uni_douche_bin_or[2, 1], 0, 
               uni_dz_or[2, 1], 0, 
               uni_tx_or[2, 1])

uni_lb <- c(uni_age_or[2, 2], 0, 
            uni_smoke_or[2, 2], 0, 
            uni_drink_bin_or[2, 2], 0, 
            uni_hormonal_or[2, 2], 0, 
            uni_sex_or[2, 2], 0, 
            1, uni_part_cat_or[2, 2], uni_part_cat_or[3, 2], 0,
            1, uni_condom_any_or[2, 2], uni_condom_any_or[3, 2], 0,
            1, uni_lub_or[2, 2], uni_lub_or[3, 2], 0,
            uni_douche_bin_or[2, 2], 0, 
            uni_dz_or[2, 2], 0, 
            uni_tx_or[2, 2])

uni_ub <- c(uni_age_or[2, 3], 0, 
            uni_smoke_or[2, 3], 0, 
            uni_drink_bin_or[2, 3], 0, 
            uni_hormonal_or[2, 3], 0, 
            uni_sex_or[2, 3], 0, 
            1, uni_part_cat_or[2, 3], uni_part_cat_or[3, 3], 0,
            1, uni_condom_any_or[2, 3], uni_condom_any_or[3, 3], 0,
            1, uni_lub_or[2, 3], uni_lub_or[3, 3], 0,
            uni_douche_bin_or[2, 3], 0, 
            uni_dz_or[2, 3], 0, 
            uni_tx_or[2, 3])
# all should be 27 long

# generate strings for OR [CI low, CI high]
uni_est_text <- c()
for(x in 1:length(uni_estim)){
  uni_est_text_x <- paste0(sprintf("%.2f", uni_estim[x]), "  [", sprintf("%.2f", uni_lb[x]), ", ", sprintf("%.2f", uni_ub[x]), "]")
  uni_est_text <- append(uni_est_text, uni_est_text_x)
}
uni_est_text <- str_replace(uni_est_text, 'p = 0.000', 'p < 0.001')
uni_est_text[uni_est_text == '1.00  [1.00, 1.00]'] <- '(reference)'
# uni_est_text should be 27 long

# forest plot
# with log x axis, just need to manually change x axis labels to non-logged values
log_estim <- uni_estim
log_estim <- ifelse(log_estim == 0, 0, log(log_estim))
log_lb <- uni_lb
log_lb <- ifelse(log_lb == 0, 0, log(log_lb))
log_ub <- uni_ub
log_ub <- ifelse(log_ub == 0, 0, log(log_ub)) 
forest(x = log_estim, ci.lb = log_lb, ci.ub = log_ub, refline = 0, header = F, 
       ilab = uni_exp, ilab.xpos = -8.5, ilab.pos = 4, 
       xlab = "", alim = c(log(0.25), log(5)), xlim = c(-8.5, 3.05), 
       rows = c(28:2), ylim = c(1, 34), 
       slab = NA, annotate = F, cex = 0.55, 
       col = c('red', NA,
               'black', NA,
               'black', NA,
               'black', NA,
               'black', NA,
               'black', 'black', 'black', NA,
               'black', 'black', 'black', NA,
               'black', 'black', 'black', NA,
               'black', NA,
               'black', NA,
               'black'),
       shade = c(rep(c(T, T, F, F), 2),
                 T, T,
                 F, F, F, F,
                 T, T, T, T,
                 F, F, F, F,
                 T, T, F, F, T),
       colshade = 'grey95',
       pch = 15, efac = 1, 
       at = c(log(0.25), log(0.5), log(1), log(2), log(3), log(4), log(5)))
text(-5.15, c(28:2), uni_n_exp, cex = 0.55, adj = 0.5)
text(-3.55, c(28:2), uni_n_clear_per, cex = 0.55, adj = 0.5)
text(-1.9, c(28:2), uni_n_mod, cex = 0.55, adj = 0.5)
text(3.05, c(28:2), uni_est_text, cex = 0.55, adj = 1,
     col = c('black', 'grey95',
             'black', 'white',
             'black', 'grey95',
             'black', 'white',
             'black', 'grey95',
             'black', 'black', 'black','white',
             'black', 'black', 'black','grey95',
             'black', 'black', 'black','white',
             'black', 'grey95',
             'black', 'white',
             'black'))
text(-8.35, 29.5, 'Characteristic', cex = 0.65, adj = 0, font = 2)
text(-5.15, 29.5, 'Yes / No', cex = 0.65, font = 2)
text(-3.55, 29.5, 'Clear / Persist', cex = 0.65, font = 2)
text(-1.9, 29.5, 'N in model', cex = 0.65, font = 2)
text(2.425, 29.5, 'OR [95% CI]', cex = 0.65, font = 2)






#####################################################################################
### forest plot of cst adjusted model to combine with mgCST forest -- in figure 4 ###
#####################################################################################

cst_dom <- c('L. crispatus', NA, NA,
             'L. gasseri, jensenii', NA,
             'L. iners', NA, NA, NA,
             'Ca. L. vaginae', NA, NA,
             'Gardnerella', NA, NA, NA, NA, NA, NA,
             'Other',
             NA)

cst_adj_exp <- c('I-A', 
                 'I-B', 
                 '',
                 'II, V', 
                 '',
                 'III-A', 
                 'III-B',
                 '',
                 '',
                 'IV-A', 
                 '',
                 '',
                 'IV-B', 
                 '', '', '', '', '',
                 '',
                 'IV-C0, IV-C3',
                 'IV-C1')

cst_adj_n_exp <- c(sum(index$cst_model[!is.na(index$condom30_any_never)] == 'I-A', na.rm = T),
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'I-B', na.rm = T),
                   NA,
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'II_V', na.rm = T),
                   NA,
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'III-A', na.rm = T),
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'III-B', na.rm = T),
                   NA,
                   NA,
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'IV-A', na.rm = T),
                   NA,
                   NA,
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'IV-B', na.rm = T),
                   NA, NA, NA, NA, NA,
                   NA,
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'IV-C03', na.rm = T),
                   sum(index$cst_model[!is.na(index$condom30_any_never)] == 'IV-C1', na.rm = T))

cst_adj_n_clear_per <- c(paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'I-A'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'I-A'] == 1)),
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'I-B'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'I-B'] == 1)),
                         NA,
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'II_V'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'II_V'] == 1)),
                         NA,
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'III-A'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'III-A'] == 1)),
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'III-B'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'III-B'] == 1)),
                         NA,
                         NA,
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-A'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-A'] == 1)),
                         NA,
                         NA,
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-B'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-B'] == 1)),
                         NA, NA, NA, NA, NA,
                         NA,
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-C03'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-C03'] == 1)),
                         paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-C1'] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$cst) & index$cst_model == 'IV-C1'] == 1)))

cst_adj_estim <- c(1,
                   cst_adj_or[2, 1],
                   0,
                   cst_adj_or[3, 1],
                   0,
                   cst_adj_or[4, 1],
                   cst_adj_or[5, 1],
                   0,
                   0,
                   cst_adj_or[6, 1],
                   0,
                   0,
                   cst_adj_or[7, 1],
                   0, 0, 0, 0, 0,
                   0,
                   cst_adj_or[8, 1],
                   cst_adj_or[9, 1])

cst_adj_lb <- c(1,
                cst_adj_or[2, 2],
                0,
                cst_adj_or[3, 2],
                0,
                cst_adj_or[4, 2],
                cst_adj_or[5, 2],
                0,
                0,
                cst_adj_or[6, 2],
                0,
                0,
                cst_adj_or[7, 2],
                0, 0, 0, 0, 0,
                0,
                cst_adj_or[8, 2],
                cst_adj_or[9, 2])

cst_adj_ub <- c(1,
                cst_adj_or[2, 3],
                0,
                cst_adj_or[3, 3],
                0,
                cst_adj_or[4, 3],
                cst_adj_or[5, 3],
                0,
                0,
                cst_adj_or[6, 3],
                0,
                0,
                cst_adj_or[7, 3],
                0, 0, 0, 0, 0,
                0,
                cst_adj_or[8, 3],
                cst_adj_or[9, 3])
# all should be 21 long

# generate strings for OR [CI low, CI high]
cst_adj_est_text <- c()
for(x in 1:length(cst_adj_estim)){
  cst_adj_est_text_x <- paste0(sprintf("%.2f", cst_adj_estim[x]), "  [", sprintf("%.2f", cst_adj_lb[x]), ", ", sprintf("%.2f", cst_adj_ub[x]), "]")
  cst_adj_est_text <- append(cst_adj_est_text, cst_adj_est_text_x)
}
cst_adj_est_text <- str_replace(cst_adj_est_text, 'p = 0.000', 'p < 0.001')
cst_adj_est_text[1] <- '(reference)'
# cst_adj_est_text should be 21 long

# forest plot
# with log x axis,  need to manually change x axis labels to non-logged values
log_estim <- cst_adj_estim
log_estim <- ifelse(log_estim == 0, 0, log(log_estim))
log_lb <- cst_adj_lb
log_lb <- ifelse(log_lb == 0, 0, log(log_lb))
log_ub <- cst_adj_ub
log_ub <- ifelse(log_ub == 0, 0, log(log_ub)) 
forest(x = log_estim, ci.lb = log_lb, ci.ub = log_ub, refline = 0, header = F, 
       ilab = cst_adj_exp, ilab.xpos = -5.875, ilab.pos = 4, 
       xlab = "", alim = c(log(0.25), log(5)), xlim = c(-8.25, 4.3), 
       rows = c(22:2), ylim = c(1, 28), 
       slab = NA, annotate = F, cex = 0.5, 
       col = c('#FE0308',
               '#FE0308', NA,
               '#7cd300',  NA,
               '#FF7200', '#ff904a', NA, NA,
               '#007070', NA, NA,
               '#122FAB', NA, NA, NA, NA, NA, NA,
               '#9ad089', '#bcecac'),
       pch = 15, efac = 2, 
       at = c(log(0.25), log(0.5), log(1), log(2), log(3), log(4), log(5)))
text(-8.25, c(22:2), cst_dom, cex = 0.5, adj = 0,
     font = c(rep(3, 9), rep(1, 3), 3, rep(1, 8)))
text(-3.35, c(22:2), cst_adj_n_exp, cex = 0.5, adj = 0.5)
text(-1.9, c(22:2), cst_adj_n_clear_per, cex = 0.5, adj = 0.5)
text(4.3, c(22:2), cst_adj_est_text, cex = 0.5, adj = 1,
     col = c('black', 'black', 'white', 'black', 'white', 'black', 'black', 'white', 'white', 'black', 'white', 'white', 'black', rep('white', 6), 'black', 'black'),
     font = c(rep(1, 9), rep(2, 11), 1))
text(-8.25, 23.7, 'Characteristic', cex = 0.53, adj = 0, font = 2)
text(-8.25, 23.05, 'taxon', cex = 0.53, adj = 0, font = 2)
text(-5.625, 23.05, 'CST', cex = 0.53, adj = 0, font = 2)
text(-3.35, 23.05, 'N', cex = 0.53, font = 2)
text(-1.88, 23.1, 'Clear / Persist', cex = 0.53, font = 2)
text(3.125, 23.05, 'aOR [95% CI]', cex = 0.53, font = 2)






#####################################################################################
### forest plot of mgcst adjusted model to combine with cst forest -- in figure 4 ###
#####################################################################################

mgcst_exp <- c('1, 2',  
               '3', 
               '',
               '7, 8, 12', 
               '',
               '9', 
               '10', 
               '11', 
               '',
               '16', 
               '17',
               '',
               '18', 
               '19', 
               '20',
               '21',
               '22', 
               '23', 
               '',
               '24, 25',
               '')

mgcst_dom <- c('  L. crispatus', NA, NA,
               '  L. gasseri, jensenii',NA,
               '  L. iners', NA, NA, NA,
               '  Ca. L. vaginae', NA, NA,
               '  Gardnerella', NA, NA, NA, NA, NA, NA,
               '  Other',
               NA)

mgcst_n_exp <- c(sum(index$mgcst[!is.na(index$condom30_any_never)] %in% 1:2, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 3, na.rm = T),
                 NA,
                 sum(index$mgcst[!is.na(index$condom30_any_never)] %in% c(7, 8, 12), na.rm = T),
                 NA,
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 9, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 10, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 11, na.rm = T),
                 NA,
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 16, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 17, na.rm = T),
                 NA,
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 18, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 19, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 20, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 21, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 22, na.rm = T),
                 sum(index$mgcst[!is.na(index$condom30_any_never)] == 23, na.rm = T),
                 NA,
                 sum(index$mgcst[!is.na(index$condom30_any_never)] %in% 24:25, na.rm = T),
                 NA)

mgcst_n_clear_per <- c(paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst %in% 1:2] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst %in% 1:2] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 3] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 3] == 1)),
                       NA,
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst %in% c(7, 8, 12)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst %in% c(7, 8, 12)] == 1)),
                       NA,
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 9] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 9] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 10] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 10] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 11] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 11] == 1)),
                       NA,
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 16] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 16] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 17] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 17] == 1)),
                       NA,
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 18] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 18] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 19] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 19] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 20] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 20] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 21] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 21] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 22] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 22] == 1)),
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 23] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst == 23] == 1)),
                       NA,
                       paste0(sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst %in% 24:25] == 0), ' / ', sum(index$outcome_persist[!is.na(index$condom30_any_never) & !is.na(index$mgcst) & index$mgcst %in% 24:25] == 1)),
                       NA)

mgcst_n_mod <- c(length(summary(mgcst_adj)[[5]]), rep(NA, 20))

mgcst_estim <- c(1,
                 mgcst_adj_or[2, 1],
                 0,
                 mgcst_adj_or[3, 1],
                 0,
                 mgcst_adj_or[4, 1],
                 mgcst_adj_or[5, 1],
                 mgcst_adj_or[6, 1],
                 0,
                 mgcst_adj_or[7, 1],
                 mgcst_adj_or[8, 1],
                 0,
                 mgcst_adj_or[9, 1],
                 mgcst_adj_or[10, 1],
                 mgcst_adj_or[11, 1],
                 mgcst_adj_or[12, 1],
                 mgcst_adj_or[13, 1],
                 mgcst_adj_or[14, 1],
                 0,
                 mgcst_adj_or[15, 1],
                 0)

mgcst_lb <- c(1,
              mgcst_adj_or[2, 2],
              0,
              mgcst_adj_or[3, 2],
              0,
              mgcst_adj_or[4, 2],
              mgcst_adj_or[5, 2],
              mgcst_adj_or[6, 2],
              0,
              mgcst_adj_or[7, 2],
              mgcst_adj_or[8, 2],
              0,
              mgcst_adj_or[9, 2],
              mgcst_adj_or[10, 2],
              mgcst_adj_or[11, 2],
              mgcst_adj_or[12, 2],
              mgcst_adj_or[13, 2],
              mgcst_adj_or[14, 2],
              0,
              mgcst_adj_or[15, 2],
              0)

mgcst_ub <- c(1,
              mgcst_adj_or[2, 3],
              0,
              mgcst_adj_or[3, 3],
              0,
              mgcst_adj_or[4, 3],
              mgcst_adj_or[5, 3],
              mgcst_adj_or[6, 3],
              0,
              mgcst_adj_or[7, 3],
              mgcst_adj_or[8, 3],
              0,
              mgcst_adj_or[9, 3],
              mgcst_adj_or[10, 3],
              mgcst_adj_or[11, 3],
              mgcst_adj_or[12, 3],
              mgcst_adj_or[13, 3],
              mgcst_adj_or[14, 3],
              0,
              mgcst_adj_or[15, 3],
              0)
# all should be 21 long

# generate strings for OR [CI low, CI high]
mgcst_est_text <- c()
for(x in 1:length(mgcst_estim)){
  mgcst_est_text_x <- paste0(sprintf("%.2f", mgcst_estim[x]), "  [", sprintf("%.2f", mgcst_lb[x]), ", ", sprintf("%.2f", mgcst_ub[x]), "]")
  mgcst_est_text <- append(mgcst_est_text, mgcst_est_text_x)
}
mgcst_est_text <- str_replace(mgcst_est_text, 'p = 0.000', 'p < 0.001')
mgcst_est_text[1] <- '(reference)'
mgcst_est_text[c(3, 5, 9, 12, 19, 21)] <- ''
# mgcst_est_text should be 21 long

# forest plot
# with log x axis,  need to manually change x axis labels to non-logged values
log_estim <- mgcst_estim
log_estim <- ifelse(log_estim == 0, 0, log(log_estim))
log_lb <- mgcst_lb
log_lb <- ifelse(log_lb == 0, 0, log(log_lb))
log_ub <- mgcst_ub
log_ub <- ifelse(log_ub == 0, 0, log(log_ub)) 
forest(x = log_estim, ci.lb = log_lb, ci.ub = log_ub, refline = 0, header = F, 
       ilab = mgcst_exp, ilab.xpos = -6.25, ilab.pos = 4, 
       xlab = "", alim = c(log(0.25), log(5)), xlim = c(-6, 4.75), 
       rows = c(22:2), ylim = c(1, 28), 
       slab = NA, annotate = F, cex = 0.5, 
       col = c('#FE0308',
               '#FE0308', NA,
               '#7cd300',  NA,
               '#FF7200', '#ff904a', '#ffad7c', NA,
               '#007070', '#579f9d', NA,
               '#122FAB', '#373db5', '#4e4cc0', '#635bca', '#756ad5', '#877adf', NA,
               '#9ad089',
               NA),
       pch = 15, efac = 2, 
       at = c(log(0.25), log(0.5), log(1), log(2), log(3), log(4), log(5)))
text(-3.85, c(22:2), mgcst_n_exp, cex = 0.5, adj = 0.5)
text(-2.15, c(22:2), mgcst_n_clear_per, cex = 0.5, adj = 0.5)
text(4.75, c(22:2), mgcst_est_text, cex = 0.5, adj = 1,
     font = c(rep(1, 9), rep(2, 4), 1, 2, rep(1, 6)))
text(-5.85, 23.05, 'mgCST', cex = 0.53, adj = 0, font = 2)
text(-3.85, 23.05, 'N', cex = 0.53, font = 2)
text(-2.15, 23.1, 'Clear / Persist', cex = 0.53, font = 2)
text(3.45, 23.05, 'aOR [95% CI]', cex = 0.53, font = 2)






######################################################################################################
### forest plot of adjusted BV, high pH, low D-LA, low L-LA, co-infection associations -- figure 5 ###
######################################################################################################

adj_exp <- c('Nugent BV',
             'High vaginal pH (>4.5)',
             'Low D-LA (<0.6 mM)',
             'Low L-LA (<1.22 mM)',
             '', '',
             'Candida spp. co-infection',
             'MG co-infection',
             'NG co-infection',
             'TV co-infection')

adj_n_exp <- c(paste0(sum(index$bv_by_nugent[!is.na(index$condom30_any_never)] == 1, na.rm = T), ' / ', sum(index$bv_by_nugent[!is.na(index$condom30_any_never)] == 0, na.rm = T)), 
               paste0(sum(index$ph_gt_45[!is.na(index$condom30_any_never)] == 1, na.rm = T), ' / ', sum(index$ph_gt_45[!is.na(index$condom30_any_never)] == 0, na.rm = T)), 
               paste0(sum(index$dla_avg_lt_06[!is.na(index$condom30_any_never)] == 1, na.rm = T),  ' / ', sum(index$dla_avg_lt_06[!is.na(index$condom30_any_never)] == 0, na.rm = T)), 
               paste0(sum(index$lla_avg_lt_122[!is.na(index$condom30_any_never)] == 1, na.rm = T), ' / ', sum(index$lla_avg_lt_122[!is.na(index$condom30_any_never)] == 0, na.rm = T)), 
               NA, NA,
               paste0(sum(index$cspp_hologic[!is.na(index$condom30_any_never)] == 1, na.rm = T),  ' / ', sum(index$cspp_hologic[!is.na(index$condom30_any_never)] == 0, na.rm = T)), 
               paste0(sum(index$mg_hologic[!is.na(index$condom30_any_never)] == 1, na.rm = T),  ' / ', sum(index$mg_hologic[!is.na(index$condom30_any_never)] == 0, na.rm = T)),
               paste0(sum(index$gc_hologic[!is.na(index$condom30_any_never)] == 1, na.rm = T),  ' / ', sum(index$gc_hologic[!is.na(index$condom30_any_never)] == 0, na.rm = T)),
               paste0(sum(index$tv_hologic[!is.na(index$condom30_any_never)] == 1, na.rm = T),  ' / ', sum(index$tv_hologic[!is.na(index$condom30_any_never)] == 0, na.rm = T)))

adj_n_clear_per <- c(paste0(sum(index$outcome_persist[!is.na(index$bv_by_nugent) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$bv_by_nugent) & !is.na(index$condom30_any_never)] == 1)),
                     paste0(sum(index$outcome_persist[!is.na(index$ph_gt_45) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$ph_gt_45) & !is.na(index$condom30_any_never)] == 1)),
                     paste0(sum(index$outcome_persist[!is.na(index$dla_avg_lt_06) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$dla_avg_lt_06) & !is.na(index$condom30_any_never)] == 1)),
                     paste0(sum(index$outcome_persist[!is.na(index$lla_avg_lt_122) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$lla_avg_lt_122) & !is.na(index$condom30_any_never)] == 1)),
                     NA, NA,
                     paste0(sum(index$outcome_persist[!is.na(index$cspp_hologic) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$cspp_hologic) & !is.na(index$condom30_any_never)] == 1)),
                     paste0(sum(index$outcome_persist[!is.na(index$mg_hologic) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$mg_hologic) & !is.na(index$condom30_any_never)] == 1)),
                     paste0(sum(index$outcome_persist[!is.na(index$gc_hologic) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$gc_hologic) & !is.na(index$condom30_any_never)] == 1)),
                     paste0(sum(index$outcome_persist[!is.na(index$tv_hologic) & !is.na(index$condom30_any_never)] == 0), ' / ', sum(index$outcome_persist[!is.na(index$tv_hologic) & !is.na(index$condom30_any_never)] == 1)))

adj_n_mod <- c(length(summary(bv_adj)[[5]]),
               length(summary(ph_adj)[[5]]),
               length(summary(dla_adj)[[5]]),
               length(summary(lla_adj)[[5]]),
               NA, NA,
               length(summary(cspp_adj)[[5]]),
               length(summary(mg_adj)[[5]]),
               length(summary(ng_adj)[[5]]),
               length(summary(tv_adj)[[5]]))

adj_estim <- c(bv_adj_or[2, 1],
               ph_adj_or[2, 1],
               dla_adj_or[2, 1],
               lla_adj_or[2, 1],
               0, 0,
               cspp_adj_or[2, 1],
               mg_adj_or[2, 1],
               ng_adj_or[2, 1],
               tv_adj_or[2, 1])

adj_lb <- c(bv_adj_or[2, 2],
            ph_adj_or[2, 2],
            dla_adj_or[2, 2],
            lla_adj_or[2, 2],
            0, 0,
            cspp_adj_or[2, 2],
            mg_adj_or[2, 2],
            ng_adj_or[2, 2],
            tv_adj_or[2, 2])

adj_ub <- c(bv_adj_or[2, 3],
            ph_adj_or[2, 3],
            dla_adj_or[2, 3],
            lla_adj_or[2, 3],
            0, 0,
            cspp_adj_or[2, 3],
            mg_adj_or[2, 3],
            ng_adj_or[2, 3],
            tv_adj_or[2, 3])
# all should be 10 long

# generate strings for OR [CI low, CI high]
adj_est_text <- c()
for(x in 1:length(adj_estim)){
  adj_est_text_x <- paste0(sprintf("%.2f", adj_estim[x]), "  [", sprintf("%.2f", adj_lb[x]), ", ", sprintf("%.2f", adj_ub[x]), "]")
  adj_est_text <- append(adj_est_text, adj_est_text_x)
}
adj_est_text <- str_replace(adj_est_text, 'p = 0.000', 'p < 0.001')
adj_est_text[adj_est_text == '1.00  [1.00, 1.00]'] <- '(reference)'
# adj_est_text should be 10 long

# forest plot
# with log x axis, just need to manually change x axis labels to non-logged values
log_estim <- adj_estim
log_estim <- ifelse(log_estim == 0, 0, log(log_estim))
log_lb <- adj_lb
log_lb <- ifelse(log_lb == 0, 0, log(log_lb))
log_ub <- adj_ub
log_ub <- ifelse(log_ub == 0, 0, log(log_ub)) 
forest(x = log_estim, ci.lb = log_lb, ci.ub = log_ub, refline = 0, header = F, 
       ilab = adj_exp, ilab.xpos = -8.5, ilab.pos = 4, 
       xlab = "", alim = c(log(0.25), log(5)), xlim = c(-8.5, 3.25), 
       rows = c(11:2), ylim = c(1, 16), 
       slab = NA, annotate = F, cex = 0.55, 
       col = c('red',
               'black',
               'red',
               'red',
               NA, NA,
               'black',
               'black',
               'black',
               'black'),
       colshade = 'grey95',
       pch = 15, efac = 1.5, 
       at = c(log(0.25), log(0.5), log(1), log(2), log(3), log(4), log(5)))
text(-5.15, c(11:2), adj_n_exp, cex = 0.55, adj = 0.5)
text(-3.55, c(11:2), adj_n_clear_per, cex = 0.55, adj = 0.5)
text(-1.9, c(11:2), adj_n_mod, cex = 0.55, adj = 0.5)
text(3.25, c(11:2), adj_est_text, cex = 0.55, adj = 1,
     col = c(rep('black', 4), 'white', 'white', rep('black', 4)))
text(-8.325, 13.4, 'Cervicovaginal', cex = 0.65, adj = 0, font = 2)
text(-8.325, 12.7, 'Microenvironment', cex = 0.65, adj = 0, font = 2)
text(-8.325, 12, 'Characteristic', cex = 0.65, adj = 0, font = 2)
text(-5.15, 12, 'Yes / No', cex = 0.65, font = 2)
text(-3.55, 12, 'Clear / Persist', cex = 0.65, font = 2)
text(-1.9, 12, 'N in model', cex = 0.65, font = 2)
text(2.56, 12, 'aOR [95% CI]', cex = 0.65, font = 2)
text(-8.325, 6, 'Co-infection', cex = 0.65, adj = 0, font = 2)
text(-5.15, 6, 'Yes / No', cex = 0.65, font = 2)
text(-3.55, 6, 'Clear / Persist', cex = 0.65, font = 2)
text(-1.9, 6, 'N in model', cex = 0.65, font = 2)
text(2.56, 6, 'aOR [95% CI]', cex = 0.65, font = 2)






#########################################
### limma voom differential abundance ###
#########################################

### differential abundance tests are restricted to taxa detected in >5% of CVL

tax_for_diff_abund <- c('Mageeibacillus_indolicus', 'Gardnerella_leopoldii_swidsinskii', 'Streptococcus_equi', 'Gardnerella_massiliensis', 'Gardnerella_vaginalis', 
                        'Escherichia_coli', 'Gardnerella_leopoldii_leopoldii', 'Gardnerella_piotii', 'Lactobacillus_iners','Cutibacterium_acnes', 
                        'Gardnerella_leopoldii_aggregata', 'Gardnerella', 'Fannyhessea_massiliense', 'Gardnerella_greenwoodii', 'Fannyhessea_vaginae', 'Dialister_sp001553355', 
                        'Gardnerella_washingtoni', 'Gardnerella_bivia', 'Lactobacillus_crispatus','Berryella_sp001552935', 'Prevotella_intermedia', 'Amygdalobacter_indicium', 
                        'Limosilactobacillus_portuensis', 'Prevotella','Aerococcus_christensenii', 'Megasphaera_lornae', 'Gardnerella_greenwoodii_intermedia', 
                        'Prevotella_bivia', 'Parvimonas_sp001552895','Gardnerella_hutchinsoni', 'Gardnerella_spNov1', 'Prevotella_timonensis', 'Prevotella_spNov3', 
                        'Limosilactobacillus_coleohominis','Gardnerella_kenyensis', 'Ca_Lachnocurva_vaginae', 'Gardnerella_rara', 'Lawsonella_clevelandensis', 
                        'Prevotella_melaninogenica', 'Lactobacillus_jensenii', 'Mobiluncus_curtisii', 'Fannyhessea_spNov3', 'Peptostreptococcus_sp000758885', 
                        'Anaerococcus_tetradius', 'Collinsella_aerofaciens', 'Prevotella_spNov1', 'Sneathia_vaginalis', 'Dialister_micraerophilus', 'Bifidobacterium',
                        'Lactobacillus_helveticus', 'Gardnerella_spNov2', 'Corynebacterium', 'Trichomonas_vaginalis', 'Sneathia_sanguinegens',
                        'Ureaplasma_parvum', 'Streptococcus', 'Lactobacillus_mulieris', 'Prevotella_amnii', 'Prevotella_sp000758925',
                        'Odoribacter_splanchnicus', 'Cryptobacteroides_spNov1', 'Bifidobacterium_longum', 'Finegoldia_magna', 'Streptococcus_mitis',
                        'Peptoniphilus_harei', 'Lactobacillus', 'Bifidobacterium_breve', 'Porphyromonas_uenonis', 'Vagococcus_penaei',
                        'Gemella_asaccharolytica', 'Arcanobacterium_sp000758825', 'Peptoniphilus_vaginalis', 'Actinomycetaceae_gZJ293', 'Bifidobacterium_adolescentis',
                        'Agathobacter_faecis', 'Bacteroides_fragilis', 'Megasphaera_hutchinsoni', 'Streptococcus_oralis', 'Prevotella_copri',
                        'Porphyromonas_sp001808555', 'Anaerococcus_mediterraneensis', 'Prevotella_sp000479005', 'Acinetobacter_baumannii', 'Streptococcus_dysgalactiae',
                        'Eubacterium_spNov1', 'Haemophilus_parainfluenzae', 'Nanoperiomorbus_sp004136275', 'Lacticaseibacillus_rhamnosus', 'Gemella_haemolysans',
                        'RUG841_sp900313795', 'Corynebacterium_pyruviciproducens', 'Stomatobaculum_sp002892395', 'Dialister', 'Staphylococcus_epidermidis',
                        'Prevotella_colorans', 'Prevotella_denticola', 'Porphyromonas_asaccharolytica', 'Prevotella_fusca', 'Prevotella_buccalis',
                        'Prevotella_spNov2', 'Prevotella_oris', 'Mobiluncus_mulieris', 'Anaerococcus', 'Ndongobacter_massiliensis',
                        'KA00274_sp001552885', 'Haemophilus_ducreyi', 'Ureaplasma_urealyticum', 'Klebsiella_pneumoniae', 'Enterococcus_faecalis',
                        'Streptococcus_anginosus', 'Lancefieldella_parvula', 'Staphylococcus_lugdunensis', 'Criibacterium_bergeronii', 'Lactobacillus_acidophilus',
                        'Aerococcus_urinae', 'Staphylococcus_aureus', 'Peptostreptococcus_anaerobius', 'Megasphaera_stantonii', 'Streptococcus_agalactiae',
                        'Ligilactobacillus_salivarius', 'Coriobacteriaceae_bacterium', 'Porphyromonas_gingivalis', 'Enterococcus_cecorum', 'Limosilactobacillus',
                        'Peptoniphilus_lacrimalis', 'Limosilactobacillus_vaginalis', 'Lactobacillus_johnsonii', 'Muribaculum_sp', 'Chlamydia_trachomatis',
                        'Anaerococcus_prevotii', 'Enterococcus_faecium', 'Anaerococcus_vaginalis', 'Bifidobacterium_bifidum', 'Lancefieldella',
                        'Lactobacillus_kefiranofaciens', 'Parvimonas_micra', 'Staphylococcus_haemolyticus', 'Corynebacterium_atypicum', 'Staphylococcus_hominis',
                        'Prevotella_corporis', 'Eggerthella_lenta', 'Prevotella_jejuni', 'Bifidobacterium_dentium', 'Gordonibacter_urolithinfaciens',
                        'Veillonella_montpellierensis', 'Lactobacillus_amylovorus', 'Lactobacillus_paragasseri', 'Bifidobacterium_infantis', 'Porphyromonas',
                        'Megasphaera', 'Sodaliphilus_spNov1', 'Sutterella_spNov1', 'Porphyromonas_crevioricanis', 'Metamycoplasma_hominis',
                        'Peptoniphilus_ivorii', 'Lactobacillus_gasseri', 'Murdochiella_vaginalis', 'Prevotella_seregens', 'Peptoniphilus_sp000952975',
                        'Limosilactobacillus_urinaemulieris', 'Streptococcus_pneumoniae', 'Streptococcus_salivarius', 'Eubacterium_rectale', 'Faecalibacillus_intestinalis',
                        'Negativicoccus_massiliensis', 'Prevotella_ruminicola', 'Porphyromonas_sp001552775', 'Acidaminococcus_intestini', 'Collinsella_sp003459245',
                        'Prevotella_disiens', 'Prevotella_sp900313215', 'Actinobaculum_massiliense', 'Gordonibacter_massiliensis', 'Sneathia',
                        'Roseburia_hominis.Roseburia', 'Streptococcus_pyogenes', 'Prevotella_ihumii', 'Prevotella_veroralis', 'Prevotella_scopos',
                        'Atopobacter_sp003664595', 'Streptococcus_pasteurianus', 'Gemella', 'UBA4285_sp900542465', 'Human_papillomavirus',
                        'Prevotella_enoeca', 'Gemella_massiliensis', 'Prevotella_sp001552765', 'Anaerobutyricum_hallii', 'Blautia_massiliensis',
                        'Prevotella_sp000163055', 'Fusobacterium_animalis', 'Bulleidia_spNov1', 'Paraprevotella_xylaniphila', 'Fenollaria_massiliensis',
                        'Levyella_massiliensis', 'Fusobacterium_necrophorum', 'Prevotella_bergensis', 'Faecalibacterium_prausnitzii', 'Fannyhessea',
                        'Enteroscipio_sp000270285', 'Ruminococcus_sp900314705', 'Olsenella_uli', 'uncultured_prokaryote', 'Alloprevotella_sp003265305',
                        'Peptoniphilus_sp000478985', 'Streptococcus_koreensis', 'Faecalitalea_cylindroides', 'Streptococcus_pseudopneumoniae', 'Streptobacillus_moniliformis',
                        'Peptoniphilus', 'Dialister_sp', 'Parvimonas', 'Tannerella_sp003033925', 'Blautia_obeum',
                        'Collinsella', 'Dysosmobacter_welbionis', 'uncultured_organism', 'Barnesiella_viscericola', 'Prevotella_sp000467895',
                        'Roseburia_intestinalis', 'Companilactobacillus_metriopterae', 'Ruminococcus_gnavus', 'Streptococcus_sp', 'Allisonella_pneumosintes',
                        'Fastidiosipila_sanguinis', 'Acetatifactor_sp900066565', 'Blautia_sp', 'Bifidobacterium_pseudocatenulatum', 'Dialister_sp900541485',
                        'Bifidobacterium_pseuocatenulatum', 'Tannerella_forsythia', 'Mordavella_sp', 'Libanicoccus_massiliensis', 'W11650_sp002999035',
                        'Treponema_phagedenis', 'Streptococcus_constellatus', 'Streptococcus_porcinus', 'Mogibacterium_pumilum', 'Streptococcus_ruminantium',
                        'Cryptobacterium_curtum', 'Lactobacillus_gallinarum', 'Streptococcus_intermedius', 'Corynebacterium_xerosis', 'Fusobacterium_pseudoperiodonticum',
                        'Leptotrichia_trevisanii', 'Fretibacterium_fastidiosum', 'Ligilactobacillus_ruminis', 'Streptococcus_respiraculi', 'Olsenella_sp001189515',
                        'Treponema_denticola', 'Mobiluncus')
# tax_for_diff_abund should have 251 elements



### generate counts and meta objects

meta <- index[!is.na(index$Lactobacillus) & !is.na(index$condom30_any_never), colnames(index) %in% c('genomics_id', 'outcome_persist', 'mg_hologic', 'lacto_dom', 'mgcst', 'sub_cst', 'age_bin', 'metro_v', 'condom30_any_never', 'subject_id')]
rownames(meta) <- meta$genomics_id
# meta should have 533 obs of 10 vars

counts <- index[, c('genomics_id', colnames(index)[grep('nc_', colnames(index))])]
counts <- counts[counts$genomics_id %in% meta$genomics_id, colnames(counts) %in% c(paste0('nc_', tax_for_diff_abund), 'genomics_id')]
# counts should have 533 obs of 252 vars



### differential abundance clear vs persist

d.m <- reshape2::melt(counts, id.vars = "genomics_id", variable.name = "taxon", value.name = "count", na.rm = T)
d.m <- left_join(d.m, meta)
d.m$subject_id <- factor(d.m$subject_id)
d.m$outcome_persist <- factor(d.m$outcome_persist, levels = c(0, 1), labels = c('clear', 'persist'))
# d.m should have 133783 obs of 12 vars

the.data <- d.m
samples.x.taxon <- the.data[the.data$count > 0,] %>% dplyr::group_by(taxon, outcome_persist) %>% dplyr::summarise(nSamples=length(unique(genomics_id)))
# samples.x.taxon should have 502 obs of 3 vars

samples.x.taxon.df <- reshape2::dcast(samples.x.taxon, taxon ~ outcome_persist, value.var = "nSamples")
samples.x.taxon.df[is.na(samples.x.taxon.df)] <- 0
samples.x.taxon.df$total <- samples.x.taxon.df$clear + samples.x.taxon.df$persist
# samples.x.taxon.df should have 251 obs of 4 vars

c <- reshape2::dcast(d.m, taxon~genomics_id, value.var = "count", fun.aggregate = sum, fill = 0)
rownames(c) <- c$taxon
c <- c[-1]
c <- c[, colSums(c) > 0]
c <- c[rowSums(c) > 0,]
c <- as.matrix(as.data.frame(round(c)))
# c should be large matrix with 133783 elements

meta.sym <- meta
meta.sym$genomics_id <- factor(meta.sym$genomics_id, levels = colnames(c))
meta.sym <- meta.sym[order(meta.sym$genomics_id),]
meta.sym$outcome_persist <- factor(meta.sym$outcome_persist, levels = c(0, 1), labels = c('clear', 'persist'))
# meta.sym should have 533 obs of 10 vars

design <- model.matrix(~meta.sym$outcome_persist + meta.sym$age_bin + meta.sym$metro_v + meta.sym$condom30_any_never)
# design should be num [1:533, 1:6]
obj.sym <- DESeqDataSetFromMatrix(countData = c, colData = meta.sym, design = design)
obj.sym$outcome_persist <- relevel(obj.sym$outcome_persist, ref = 'clear')
# obj.sym should be DESeqDataSet

# Normalize the count data to account for differences in sequencing depth across samples. The type="poscounts" option is used when there are many zero counts, which can be common in sparse datasets.
obj.sym = estimateSizeFactors(obj.sym, type = 'poscounts')
# obj.sym should be DESeqDataSet

# Estimates the dispersion parameter for each gene, which is crucial for modeling the variability in count data. The fitType="local" option fits a local regression to the dispersion estimates, which can be more flexible and accurate for certain datasets.
obj.sym = estimateDispersions(obj.sym, fitType = 'local')
# obj.sym should be DESeqDataSet

# limma + voom
# Extract normalized counts from the DESeq2 object and creates a DGEList object for use with limma.
nc <- counts(obj.sym, normalized = T)
# nc should be large matrix with 133783 elements

# Transform the count data to log2-counts per million (logCPM) and estimates the mean-variance relationship. The block=subject_id argument accounts for repeated measures.
# may take a few minutes
v <- voom(nc, design, plot = T, block = meta.sym$subject_id)
# v should be EList

# Estimate the correlation between repeated measures or within blocks, which is used to adjust the linear model for these dependencies.
# may take a few minutes
cor <- duplicateCorrelation(nc, design, block = meta.sym$subject_id)
# cor should be list of 3

# Fit a linear model to normalized data. 
fit_repeat <- lmFit(v, design, block = meta.sym$subject_id, correlation = cor$consensus.correlation)
# fit_repeat should be formal class MArrayLM

#  Apply empirical Bayes moderation to the standard errors of the estimated coefficients.
tmp <- eBayes(fit_repeat)
tmp$coef <- fit_repeat$coefficients[, 'meta.sym$outcome_persistpersist']
tmp$OR <- exp(tmp$coef)
# tmp should be formal class MArrayLM
top.table <- topTable(tmp, coef = 'meta.sym$outcome_persistpersist', n = Inf, confint = T)
top.table$SE <- top.table$logFC / top.table$t
top.table$taxon <- rownames(top.table)
top.table$nSamples <- samples.x.taxon.df$total[match(top.table$taxon, samples.x.taxon.df$taxon)]
top.table$label <- top.table$taxon
top.table$label <- gsub('\\_', ' ', top.table$label)
top.table$label <- gsub('nc ', '', top.table$label)
top.table$report <- 0
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC < 0] <- 1
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC > 0 & top.table$taxon %in% top.table$taxon[grep('Gardnerella', top.table$taxon)]] <- 1
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC > 0 & top.table$taxon %in% top.table$taxon[grep('Fannyhessea', top.table$taxon)]] <- 1
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC > 0 & top.table$taxon %in% top.table$taxon[grep('Megasphaera', top.table$taxon)]] <- 1
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC > 0 & top.table$taxon %in% top.table$taxon[grep('Mobiluncus', top.table$taxon)]] <- 1
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC > 0 & top.table$taxon %in% top.table$taxon[grep('Sneathia', top.table$taxon)]] <- 1
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC > 0 & top.table$taxon %in% top.table$taxon[grep('Dialister', top.table$taxon)]] <- 1
top.table$report[top.table$adj.P.Val < 0.01 & top.table$logFC > 0 & top.table$taxon %in% c('nc_Amygdalobacter_indicium', 'nc_Berryella_sp001552935', 'nc_Ca_Lachnocurva_vaginae', 
                                                                                           'nc_Chlamydia_trachomatis', 'nc_Mageeibacillus_indolicus', 'nc_Metamycoplasma_hominis')] <- 1
top.table$label[top.table$report == 0] <- ''
top.table$label[top.table$label == 'Ca Lachnocurva vaginae'] <- 'Ca. Lachnocurva vaginae'
top.table$prev <- 0
top.table$prev[grep('Prevotella', top.table$taxon)] <- 1
top.table$prev[top.table$adj.P.Val > 0.01] <- 0
top.table$prev[top.table$prev == 0] <- NA
# top.table should have 251 obs of 14 vars

sig_01_persist <- top.table$taxon[top.table$adj.P.Val < 0.01]
# sig_01_persist should have 119 elements
sig_01_persist_enrich <- top.table$taxon[top.table$adj.P.Val < 0.01 & top.table$logFC > 0]
# sig_01_persist_enrich should have 111 elements

# volcano plot -- in figure 6
limma_voom_1 <- ggplot(top.table, aes(x = logFC, y = -log10(adj.P.Val), color = factor(prev), label = label)) +
  geom_point(size = 0.1) +
  scale_color_manual(values = c('red'), na.value = 'black',
                     limits = c('1'),
                     labels = c(expression(paste(italic('Prevotella'), ' spp.')))) +
  guides(colour = guide_legend(override.aes = list(size = 1))) +
  ggrepel::geom_text_repel(size = 1.6, segment.size = 0.2, max.overlaps = 1000, force = 50, fontface = 'italic', min.segment.length = 0) +
  xlab(expression(paste(log[2], '(relative abundance ratio)'))) +
  ylab(expression(paste('-', log[10], '(BH-adjusted p)'))) +
  geom_vline(xintercept = 0, linetype = 'dashed', linewidth = 0.2) +
  geom_hline(yintercept = -log10(0.01), linetype = 'dashed', linewidth = 0.4) +
  theme_bw() +
  theme(text = element_text(size = 10), legend.title = element_blank(), legend.position = c(0.8575, 0.11),
        legend.box.background = element_rect(colour = 'black', linewidth = 0.6),
        legend.margin = margin(0, 5, 0, 0), legend.text = element_text(margin = margin(0, 0, 0, -1), size = 7)
  )
# limma_voom_1

# volcano plot with Prevotellas labeled -- supplemental figure 3
top.table$label <- top.table$taxon
top.table$label <- gsub('\\_', ' ', top.table$label)
top.table$label <- gsub('nc ', '', top.table$label)
top.table$label[is.na(top.table$prev)] <- NA
limma_voom_1_prev <- ggplot(top.table, aes(x = logFC, y = -log10(adj.P.Val), label = label)) +
  geom_point(aes(color = factor(prev)), size = 0.1) +
  scale_color_manual(values = c('red'), na.value = 'black',
                     limits = c('1'),
                     labels = c(expression(paste(italic('Prevotella'), ' spp.')))) +
  guides(colour = guide_legend(override.aes = list(size = 1))) +
  ggrepel::geom_text_repel(size = 1.9, segment.size = 0.2, max.overlaps = 1000, force = 173, fontface = 'italic') +
  xlab(expression(paste(log[2], '(relative abundance ratio)'))) +
  ylab(expression(paste('-', log[10], '(BH-adjusted p)'))) +
  geom_vline(xintercept = 0, linetype = 'dashed', linewidth = 0.2) +
  geom_hline(yintercept = -log10(0.01), linetype = 'dashed', linewidth = 0.4) +
  theme_bw() +
  theme(text = element_text(size = 10), legend.title = element_blank(), legend.position = c(0.8575, 0.11),
        legend.box.background = element_rect(colour = 'black', linewidth = 0.6),
        legend.margin = margin(0, 5, 0, 0), legend.text = element_text(margin = margin(0, 0, 0, -1), size = 7)
  )
# limma_voom_1_prev

# box + dot plot of relative abundances of sig results -- supplemental figure 4
tax_01 <- top.table$taxon[top.table$adj.P.Val < 0.01]
tax_01 <- gsub('nc_', '', tax_01)
# tax_01 should be 119 long
plot <- index[!is.na(index$mgcst) & !is.na(index$condom30_any_never), 
              colnames(index) %in% c('genomics_id', 'outcome_persist', tax_01)]
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'outcome_persist'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'outcome_persist')])
plot <- plot %>% dplyr::rename(bug = variable,
                               ra = value)
plot$bug <- factor(plot$bug, levels = unique(as.character(plot$bug))[order(unique(as.character(plot$bug)))],
                   labels = c('<i>Acidaminococcus intestini</i>', 
                              '<i>Actinomycetaceae</i> gZJ293',
                              '<i>Aerococcus urinae</i>',
                              '<i>Alloprevotella</i> sp003265305',
                              '<i>Amygdalobacter indicium</i>',
                              '<i>Anaerobutyricum hallii</i>',
                              '<i>Anaerococcus prevotii</i>', 
                              '<i>Barnesiella viscericola</i>',
                              '<i>Berryella</i> sp001552935',
                              '<i>Bifidobacterium pseudocatenulatum</i>',
                              '<i>Bulleidia</i> spNov1',
                              '"<i>Ca.</i> Lachnocurva vaginae"', 
                              '<i>Chlamydia trachomatis</i>',
                              '<i>Companilactobacillus metriopterae</i>',
                              '<i>Corynebacterium xerosis</i>',
                              '<i>Cryptobacterium curtum</i>',
                              '<i>Cryptobacteroides</i> spNov1',
                              '<i>Dialister</i>',
                              '<i>Dialister micraerophilus</i>',
                              '<i>Dialister</i> sp001553355',
                              '<i>Eggerthella lenta</i>', 
                              '<i>Enteroscipio</i> sp000270285',
                              '<i>Eubacterium</i> spNov1',
                              '<i>Faecalibacillus intestinalis</i>',
                              '<i>Fannyhessea</i>',
                              '<i>Fannyhessea</i> spNov3',
                              '<i>Fannyhessea vaginae</i>',
                              '<i>Fenollaria massiliensis</i>',
                              '<i>Fretibacterium fastidiosum</i>',
                              '<i>Fusobacterium necrophorum</i>',
                              '<i>Gardnerella hutchinsoni</i>', 
                              '<i>Gardnerella massiliensis</i>', 
                              '<i>Gardnerella vaginalis</i>', 
                              '<i>Gemella</i>',
                              '<i>Gemella asaccharolytica</i>',
                              '<i>Gemella massiliensis</i>',
                              '<i>Gordonibacter massiliensis</i>',
                              '<i>Gordonibacter urolithinfaciens</i>',
                              'KA00274 sp001552885',
                              '<i>Lacticaseibacillus rhamnosus</i>',
                              '<i>Lactobacillus</i>',
                              '<i>Lactobacillus acidophilus</i>',
                              '<i>Lactobacillus gasseri</i>', 
                              '<i>Lactobacillus helveticus</i>',
                              '<i>Lactobacillus jensenii</i>',
                              '<i>Lactobacillus johnsonii</i>', 
                              '<i>Lactobacillus paragasseri</i>',
                              '<i>Lancefieldella</i>',
                              '<i>Lancefieldella parvula</i>',
                              '<i>Leptotrichia trevisanii</i>',
                              '<i>Libanicoccus massiliensis</i>',
                              '<i>Mageeibacillus indolicus</i>',
                              '<i>Megasphaera</i>',
                              '<i>Megasphaera hutchinsoni</i>',
                              '<i>Megasphaera lornae</i>',
                              '<i>Megasphaera stantonii</i>',
                              '<i>Metamycoplasma hominis</i>',
                              '<i>Mobiluncus</i>',
                              '<i>Mogibacterium pumilum</i>',
                              '<i>Mordavella</i> sp',
                              '<i>Murdochiella vaginalis</i>',
                              '<i>Muribaculum</i> sp',
                              '<i>Negativicoccus massiliensis</i>', 
                              '<i>Olsenella</i> sp001189515', 
                              '<i>Olsenella uli</i>',
                              '<i>Paraprevotella xylaniphila</i>',
                              '<i>Parvimonas</i>',
                              '<i>Parvimonas</i> sp001552895',
                              '<i>Peptoniphilus</i>',
                              '<i>Peptoniphilus ivorii</i>',
                              '<i>Peptoniphilus lacrimalis</i>',
                              '<i>Peptoniphilus</i> sp000478985', 
                              '<i>Peptoniphilus</i> sp000952975',
                              '<i>Porphyromonas</i>',
                              '<i>Porphyromonas asaccharolytica</i>',
                              '<i>Porphyromonas crevioricanis</i>',
                              '<i>Porphyromonas gingivalis</i>',
                              '<i>Porphyromonas uenonis</i>',
                              '<i>Prevotella</i>',
                              '<i>Prevotella amnii</i>',
                              '<i>Prevotella buccalis</i>',
                              '<i>Prevotella corporis</i>', 
                              '<i>Prevotella denticola</i>',
                              '<i>Prevotella disiens</i>',
                              '<i>Prevotella enoeca</i>',
                              '<i>Prevotella fusca</i>',
                              '<i>Prevotella ihumii</i>', 
                              '<i>Prevotella intermedia</i>',
                              '<i>Prevotella jejuni</i>',
                              '<i>Prevotella melaninogenica</i>',
                              '<i>Prevotella oris</i>',
                              '<i>Prevotella ruminicola</i>',
                              '<i>Prevotella scopos</i>',
                              '<i>Prevotella seregens</i>',
                              '<i>Prevotella</i> sp000163055',
                              '<i>Prevotella</i> sp000467895',
                              '<i>Prevotella</i> sp000479005',
                              '<i>Prevotella</i> sp000758925',
                              '<i>Prevotella</i> sp001552765',
                              '<i>Prevotella</i> spNov3',
                              '<i>Prevotella timonensis</i>',
                              '<i>Prevotella veroralis</i>',
                              '<i>Roseburia hominis</i>',
                              '<i>Ruminococcus</i> sp900314705',
                              '<i>Sneathia</i>',
                              '<i>Sneathia sanguinegens</i>',
                              '<i>Sneathia vaginalis</i>',
                              '<i>Sodaliphilus</i> spNov1',
                              '<i>Stomatobaculum</i> sp002892395',
                              '<i>Streptobacillus moniliformis</i>',
                              '<i>Streptococcus intermedius</i>',
                              '<i>Streptococcus koreensis</i>',
                              '<i>Streptococcus respiraculi</i>',
                              '<i>Streptococcus ruminantium</i>', 
                              '<i>Sutterella</i> spNov1',
                              '<i>Tannerella forsythia</i>',
                              '<i>Tannerella</i> sp003033925',
                              '<i>Treponema phagedenis</i>',
                              'W11650 sp002999035'))
# going to manually log transform the data to retain 0s
plot$ra <- 100*plot$ra
plot$ra[plot$ra > 0] <- log10(plot$ra[plot$ra > 0])
min(plot$ra)
plot$ra[plot$ra == 0] <- -7
# plot should have 63427 obs of 4 vars

limma_voom_1_ra <- ggplot(plot, aes(x = factor(outcome_persist, labels = c('Clearance', 'Persistence')), y = ra)) +
  geom_boxplot(lwd = 0.25, outliers = F) +
  geom_jitter(width = 0.25, height = 0.1, size = 0.0005, shape = 20) +
  scale_y_continuous(breaks = c(-7, -6, -5, -4, -3, -2, -1, 0, 1), labels = c('0', '0.000001', '0.00001', '0.0001', '0.001', '0.01', '0.1', '1', '10')) +
  facet_wrap(~bug, ncol = 11, scales = 'free_y') +
  xlab('Index visit type') +
  ylab('Relative abundance %') +
  theme_light(base_size = 7) +
  theme(axis.text.x = element_text(angle = 40, vjust = 0.7),
        strip.text = ggtext::element_markdown(), strip.background = element_rect(fill = 'grey40'))
# limma_voom_1_ra

# summary data for relative abundances
check <- as.data.frame(index[!is.na(index$mgcst), colnames(index) %in% c('outcome_persist', tax_01)])
max <- check[,colnames(check) != 'outcome_persist'] %>% sapply(max)
max <- max*100
summary(max)
sum(max <= 0.1) # 36
sum(max > 0.1) # 83
sum(max <= 1) # 75
sum(max > 1) # 44
sum(max > 10) # 20
sum(max > 25) # 14
sum(max > 50) # 7
summary(max[names(max) %in% c('Acidaminococcus_intestini', 'Fenollaria_massiliensis', 'Fusobacterium_necrophorum', 'Mageeibacillus_indolicus', 'Porphyromonas_crevioricanis', 'Porphyromonas_uenonis', 'Prevotella_intermedia', 'Treponema_phagedenis')])
med <- check[,colnames(check) != 'outcome_persist'] %>% sapply(median)
med <- med*100
summary(med)
sum(med <= 0.1) # 102
sum(med > 0.1) # 17
names(med[med > 0.1])[order(names(med[med > 0.1]))]
sum(med <= 1) # 118
sum(med > 1) # 1
names(med)[med > 1]
summary(med[names(med) %in% c('Acidaminococcus_intestini', 'Fenollaria_massiliensis', 'Fusobacterium_necrophorum', 'Mageeibacillus_indolicus', 'Porphyromonas_crevioricanis', 'Porphyromonas_uenonis', 'Prevotella_intermedia', 'Treponema_phagedenis')])



### differential abundance clear vs persist, among CST IV-A

# restrict meta and counts
meta_iva <- meta[meta$sub_cst == 'IV-A',]
# meta_iva should have 89 obs of 10 vars
counts_iva <- counts[counts$genomics_id %in% meta_iva$genomics_id,]
# counts_iva should have 89 obs of 252 vars

d.m <- reshape2::melt(counts_iva, id.vars = "genomics_id", variable.name = "taxon", value.name = "count", na.rm = T)
d.m <- left_join(d.m, meta_iva)
d.m$subject_id <- factor(d.m$subject_id)
d.m$outcome_persist <- factor(d.m$outcome_persist, levels = c(0, 1), labels = c('clear', 'persist'))
# d.m should have 22339 obs of 12 vars

the.data <- d.m
samples.x.taxon <- the.data[the.data$count > 0,] %>% dplyr::group_by(taxon, outcome_persist) %>% dplyr::summarise(nSamples=length(unique(genomics_id)))
# samples.x.taxon should have 502 obs of 3 vars

samples.x.taxon.df <- reshape2::dcast(samples.x.taxon, taxon ~ outcome_persist, value.var = "nSamples")
samples.x.taxon.df[is.na(samples.x.taxon.df)] <- 0
samples.x.taxon.df$total <- samples.x.taxon.df$clear + samples.x.taxon.df$persist
# samples.x.taxon.df should have 251 obs of 4 vars

c <- reshape2::dcast(d.m, taxon~genomics_id, value.var = "count", fun.aggregate = sum, fill = 0)
rownames(c) <- c$taxon
c <- c[-1]
c <- c[, colSums(c) > 0]
c <- c[rowSums(c) > 0,]
c <- as.matrix(as.data.frame(round(c)))
# c should be num [1:251, 1:89]

meta_iva.sym <- meta_iva
meta_iva.sym$genomics_id <- factor(meta_iva.sym$genomics_id, levels = colnames(c))
meta_iva.sym <- meta_iva.sym[order(meta_iva.sym$genomics_id),]
meta_iva.sym$outcome_persist <- factor(meta_iva.sym$outcome_persist, levels = c(0, 1), labels = c('clear', 'persist'))
# meta_iva.sym should have 89 obs of 10 vars

design <- model.matrix(~meta_iva.sym$outcome_persist + meta_iva.sym$age_bin + meta_iva.sym$metro_v + meta_iva.sym$condom30_any_never)
# design should be num [1:89, 1:6]
obj.sym <- DESeqDataSetFromMatrix(countData = c, colData = meta_iva.sym, design = design)
obj.sym$outcome_persist <- relevel(obj.sym$outcome_persist, ref = 'clear')
# obj.sym should be formal class DESeqDataSet

# Normalize the count data to account for differences in sequencing depth across samples. The type="poscounts" option is used when there are many zero counts, which can be common in sparse datasets.
obj.sym = estimateSizeFactors(obj.sym, type = 'poscounts')
# obj.sym should be formal class DESeqDataSet

# Estimates the dispersion parameter for each gene, which is crucial for modeling the variability in count data. The fitType="local" option fits a local regression to the dispersion estimates, which can be more flexible and accurate for certain datasets.
obj.sym = estimateDispersions(obj.sym, fitType = 'local')
# obj.sym should be formal class DESeqDataSet

# limma + voom
# Extract normalized counts from the DESeq2 object and creates a DGEList object for use with limma.
nc <- counts(obj.sym, normalized = T)
# nc should be num [1:251, 1:89]

# Transform the count data to log2-counts per million (logCPM) and estimates the mean-variance relationship. The block=subject_id argument accounts for repeated measures.
v <- voom(nc, design, plot = T, block = meta_iva.sym$subject_id)
# v should be formal class EList

# Estimate the correlation between repeated measures or within blocks, which is used to adjust the linear model for these dependencies.
cor <- duplicateCorrelation(nc, design, block = meta_iva.sym$subject_id)
# cor should be list of 3

# Fit a linear model to normalized data. 
fit_repeat <- lmFit(v, design, block = meta_iva.sym$subject_id, correlation = cor$consensus.correlation)
# fit_repeat should be formal class MArrayLM

#  Apply empirical Bayes moderation to the standard errors of the estimated coefficients.
tmp <- eBayes(fit_repeat)
tmp$coef <- fit_repeat$coefficients[, 'meta_iva.sym$outcome_persistpersist']
tmp$OR <- exp(tmp$coef)
# tmp should be formal class MArrayLM
top.table <- topTable(tmp, coef = 'meta_iva.sym$outcome_persistpersist', n = Inf, confint = T)
top.table$SE <- top.table$logFC / top.table$t
top.table$taxon <- rownames(top.table)
top.table$nSamples <- samples.x.taxon.df$total[match(top.table$taxon, samples.x.taxon.df$taxon)]
top.table$label <- paste(top.table$taxon, ', n=', top.table$nSamples, sep = '')
top.table$label <- gsub('\\_', ' ', top.table$label)
top.table$label <- gsub('nc ', '', top.table$label)
top.table$label[top.table$adj.P.Val >= 0.05] <- ''
# top.table should have 251 obs of 12 vars

sig_1 <- top.table$taxon[top.table$adj.P.Val < 0.1]
# sig_1 should have 0 elements



### differential abundance clear vs persist, among mgCSTs 16 and 17

# restrict meta and counts
meta_1617 <- meta[meta$mgcst %in% 16:17,]
# meta_1617 should have 120 obs of 10 vars
counts_1617 <- counts[counts$genomics_id %in% meta_1617$genomics_id,]
# counts_1617 should have 120 obs of 252 vars

d.m <- reshape2::melt(counts_1617, id.vars = "genomics_id", variable.name = "taxon", value.name = "count", na.rm = T)
d.m <- left_join(d.m, meta_1617)
d.m$subject_id <- factor(d.m$subject_id)
d.m$outcome_persist <- factor(d.m$outcome_persist, levels = c(0, 1), labels = c('clear', 'persist'))
# d.m should have 30120 obs of 12 vars

the.data <- d.m
samples.x.taxon <- the.data[the.data$count > 0,] %>% dplyr::group_by(taxon, outcome_persist) %>% dplyr::summarise(nSamples=length(unique(genomics_id)))
# samples.x.taxon should have 502 obs of 3 vars

samples.x.taxon.df <- reshape2::dcast(samples.x.taxon, taxon ~ outcome_persist, value.var = "nSamples")
samples.x.taxon.df[is.na(samples.x.taxon.df)] <- 0
samples.x.taxon.df$total <- samples.x.taxon.df$clear + samples.x.taxon.df$persist
# samples.x.taxon.df should have 251 obs of 4 vars

c <- reshape2::dcast(d.m, taxon~genomics_id, value.var = "count", fun.aggregate = sum, fill = 0)
rownames(c) <- c$taxon
c <- c[-1]
c <- c[, colSums(c) > 0]
c <- c[rowSums(c) > 0,]
c <- as.matrix(as.data.frame(round(c)))
# c should be num [1:251, 1:120]

meta_1617.sym <- meta_1617
meta_1617.sym$genomics_id <- factor(meta_1617.sym$genomics_id, levels = colnames(c))
meta_1617.sym <- meta_1617.sym[order(meta_1617.sym$genomics_id),]
meta_1617.sym$outcome_persist <- factor(meta_1617.sym$outcome_persist, levels = c(0, 1), labels = c('clear', 'persist'))
# meta_1617.sym should have 120 obs of 10 vars

design <- model.matrix(~meta_1617.sym$outcome_persist + meta_1617.sym$age_bin + meta_1617.sym$metro_v + meta_1617.sym$condom30_any_never)
# design should be num [1:120, 1:6]
obj.sym <- DESeqDataSetFromMatrix(countData = c, colData = meta_1617.sym, design = design)
obj.sym$outcome_persist <- relevel(obj.sym$outcome_persist, ref = 'clear')
# obj.sym should be formal class DESeqDataSet

# Normalize the count data to account for differences in sequencing depth across samples. The type="poscounts" option is used when there are many zero counts, which can be common in sparse datasets.
obj.sym = estimateSizeFactors(obj.sym, type = 'poscounts')
# obj.sym should be formal class DESeqDataSet

# Estimates the dispersion parameter for each gene, which is crucial for modeling the variability in count data. The fitType="local" option fits a local regression to the dispersion estimates, which can be more flexible and accurate for certain datasets.
obj.sym = estimateDispersions(obj.sym, fitType = 'local')
# obj.sym should be large DESeqDataSet

# limma + voom
# Extract normalized counts from the DESeq2 object and creates a DGEList object for use with limma.
nc <- counts(obj.sym, normalized = T)
# nc should be num [1:251, 1:120]

# Transform the count data to log2-counts per million (logCPM) and estimates the mean-variance relationship. The block=subject_id argument accounts for repeated measures.
v <- voom(nc, design, plot = T, block = meta_1617.sym$subject_id)
# v should be formal class EList

# Estimate the correlation between repeated measures or within blocks, which is used to adjust the linear model for these dependencies.
cor <- duplicateCorrelation(nc, design, block = meta_1617.sym$subject_id)
# cor should be list of 3

# Fit a linear model to normalized data. 
fit_repeat <- lmFit(v, design, block = meta_1617.sym$subject_id, correlation = cor$consensus.correlation)
# fit_repeat should be formal class MArrayLM

#  Apply empirical Bayes moderation to the standard errors of the estimated coefficients.
tmp <- eBayes(fit_repeat)
tmp$coef <- fit_repeat$coefficients[, 'meta_1617.sym$outcome_persistpersist']
tmp$OR <- exp(tmp$coef)
# tmp should be formal class MArrayLM
top.table <- topTable(tmp, coef = 'meta_1617.sym$outcome_persistpersist', n = Inf, confint = T)
top.table$SE <- top.table$logFC / top.table$t
top.table$taxon <- rownames(top.table)
top.table$nSamples <- samples.x.taxon.df$total[match(top.table$taxon, samples.x.taxon.df$taxon)]
top.table$label <- paste(top.table$taxon, ', n=', top.table$nSamples, sep = '')
top.table$label <- gsub('\\_', ' ', top.table$label)
top.table$label <- gsub('nc ', '', top.table$label)
top.table$label[top.table$adj.P.Val >= 0.05] <- ''
# top.table should have 251 obs of 12 vars

sig_1 <- top.table$taxon[top.table$adj.P.Val < 0.1]
# sig_1 should have 0 elements



### differential abundance mgCST18 versus other gardnerella mgCSTs, excluding 20

# restrict meta and counts to mgCSTs 18, 19, 21:23, make exposure variable (indicator of mgCST 18) in meta
meta_5 <- meta[meta$mgcst %in% c(18, 19, 21:23),]
meta_5$mgcst18 <- ifelse(meta_5$mgcst == 18, 1, 0)
# meta_5 should have 109 obs of 11 vars
counts_5 <- counts[counts$genomics_id %in% meta_5$genomics_id,]
# counts_5 should have 109 obs of 252 vars

d.m <- reshape2::melt(counts_5, id.vars = "genomics_id", variable.name = "taxon", value.name = "count", na.rm = T)
d.m <- left_join(d.m, meta_5)
d.m$subject_id <- factor(d.m$subject_id)
d.m$mgcst18 <- factor(d.m$mgcst18, levels = c(0, 1), labels = c('other', '18'))
# d.m should have 27359 obs of 13 vars

the.data <- d.m
samples.x.taxon <- the.data[the.data$count > 0,] %>% dplyr::group_by(taxon, mgcst18) %>% dplyr::summarise(nSamples=length(unique(genomics_id)))
# samples.x.taxon should have 502 obs of 3 vars

samples.x.taxon.df <- reshape2::dcast(samples.x.taxon, taxon ~ mgcst18, value.var = "nSamples")
samples.x.taxon.df[is.na(samples.x.taxon.df)] <- 0
samples.x.taxon.df$total <- samples.x.taxon.df$other + samples.x.taxon.df$'18'
# samples.x.taxon.df should have 251 obs of 4 vars

c <- reshape2::dcast(d.m, taxon~genomics_id, value.var = "count", fun.aggregate = sum, fill = 0)
rownames(c) <- c$taxon
c <- c[-1]
c <- c[, colSums(c) > 0]
c <- c[rowSums(c) > 0,]
c <- as.matrix(as.data.frame(round(c)))
# c should be num [1:251, 1:109]

meta_5.sym <- meta_5
meta_5.sym$genomics_id <- factor(meta_5.sym$genomics_id, levels = colnames(c))
meta_5.sym <- meta_5.sym[order(meta_5.sym$genomics_id),]
meta_5.sym$mgcst18 <- factor(meta_5.sym$mgcst18, levels = c(0, 1), labels = c('other', '18'))
# meta_5.sym should have 109 obs of 11 vars

design <- model.matrix(~meta_5.sym$mgcst18 + meta_5.sym$age_bin + meta_5.sym$metro_v + meta_5.sym$condom30_any_never)
# design should be num [1:109, 1:6]
obj.sym <- DESeqDataSetFromMatrix(countData = c, colData = meta_5.sym, design = design)
obj.sym$mgcst18 <- relevel(obj.sym$mgcst18, ref = 'other')
# obj.sym should be formal class DESeqDataSet

# Normalize the count data to account for differences in sequencing depth across samples. The type="poscounts" option is used when there are many zero counts, which can be common in sparse datasets.
obj.sym = estimateSizeFactors(obj.sym, type = 'poscounts')
# obj.sym should be formal class DESeqDataSet

# Estimates the dispersion parameter for each gene, which is crucial for modeling the variability in count data. The fitType="local" option fits a local regression to the dispersion estimates, which can be more flexible and accurate for certain datasets.
obj.sym = estimateDispersions(obj.sym, fitType = 'local')
# obj.sym should be large DESeqDataSet

# limma + voom
# Extract normalized counts from the DESeq2 object and creates a DGEList object for use with limma.
nc <- counts(obj.sym, normalized = T)
# nc should be num [1:251, 1:109]

# Transform the count data to log2-counts per million (logCPM) and estimates the mean-variance relationship. The block=subject_id argument accounts for repeated measures.
v <- voom(nc, design, plot = T, block = meta_5.sym$subject_id)
# v should be formal class EList

# Estimate the correlation between repeated measures or within blocks, which is used to adjust the linear model for these dependencies.
cor <- duplicateCorrelation(nc, design, block = meta_5.sym$subject_id)
# cor should be list of 3

# Fit a linear model to normalized data. 
fit_repeat <- lmFit(v, design, block = meta_5.sym$subject_id, correlation = cor$consensus.correlation)
# fit_repeat should be formal class MArrayLM

#  Apply empirical Bayes moderation to the standard errors of the estimated coefficients.
tmp <- eBayes(fit_repeat)
tmp$coef <- fit_repeat$coefficients[, 'meta_5.sym$mgcst1818']
tmp$OR <- exp(tmp$coef)
# tmp should be formal class MArrayLM
top.table <- topTable(tmp, coef = 'meta_5.sym$mgcst1818', n = Inf, confint = T)
top.table$SE <- top.table$logFC / top.table$t
top.table$taxon <- rownames(top.table)
top.table$nSamples <- samples.x.taxon.df$total[match(top.table$taxon, samples.x.taxon.df$taxon)]
top.table$label <- top.table$taxon
top.table$label <- gsub('\\_', ' ', top.table$label)
top.table$label <- gsub('nc ', '', top.table$label)
top.table$label[top.table$adj.P.Val >= 0.05] <- ''
top.table$label[top.table$label  == 'Gardnerella greenwoodii intermedia'] <- 'Gardnerella greenwoodii subsp. intermedia'
# top.table should have 251 obs of 12 vars

sig_05_18 <- top.table$taxon[top.table$adj.P.Val < 0.05]
# sig_05_18 should have 11 elements
sig_05_18_enrich <- top.table$taxon[top.table$adj.P.Val < 0.05 & top.table$logFC > 0]
# sig_05_18_enrich should have 1 element

# volcano plot -- in figure 6
limma_voom_5 <- ggplot(top.table, aes(x = logFC, y = -log10(adj.P.Val), label = label)) +
  geom_point(size = 0.1) +
  ggrepel::geom_text_repel(fontface = 'italic', size = 1.93, segment.size = 0.2, max.overlaps = 1000, force = 25, min.segment.length = 0) +
  xlab(expression(paste(log[2], '(relative abundance ratio)'))) +
  ylab(expression(paste('-', log[10], '(BH-adjusted p)'))) +
  geom_vline(xintercept = 0, linetype = 'dashed', linewidth = 0.2) +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', linewidth = 0.4) +
  theme_bw() +
  theme(text = element_text(size = 10),
        legend.position = 'bottom')
# limma_voom_5

# box + dot plot of relative abundances of sig results -- in supplemental figure 5
tax_05 <- top.table$taxon[top.table$adj.P.Val < 0.05]
tax_05 <- gsub('nc_', '', tax_05)
# tax_05 should be 11 long
plot <- index[!is.na(index$mgcst) & !is.na(index$condom30_any_never) & index$mgcst %in% c(18, 19, 21:23), 
              colnames(index) %in% c('genomics_id', 'mgcst', tax_05)]
plot$mgcst18 <- ifelse(plot$mgcst == 18, 1, 0)
plot <- plot[, colnames(plot) != 'mgcst']
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'mgcst18'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'mgcst18')])
plot <- plot %>% dplyr::rename(bug = variable,
                               ra = value)
plot$bug <- factor(plot$bug, levels = unique(as.character(plot$bug))[order(unique(as.character(plot$bug)))],
                   labels = c('<i>Cryptobacterium curtum</i>',
                              '<i>Gardnerella greenwoodii</i>',
                              '<i>Gardnerella greenwoodii</i><br>subsp. <i>intermedia</i>',
                              '<i>Gardnerella hutchinsoni</i>', 
                              '<i>Gardnerella kenyensis</i>', 
                              '<i>Gardnerella massiliensis</i>', 
                              '<i>Gardnerella</i> spNov1',
                              '<i>Gardnerella vaginalis</i>', 
                              '<i>Gardnerella washingtoni</i>', 
                              '<i>Gordonibacter urolithinfaciens</i>', 
                              '<i>Ureaplasma parvum</i>'))
# going to manually log transform the data to retain 0s
plot$ra <- 100*plot$ra
plot$ra[plot$ra > 0] <- log10(plot$ra[plot$ra > 0])
min(plot$ra)
plot$ra[plot$ra == 0] <- -6
# plot should have 1199 obs of 4 vars

limma_voom_5_ra <- ggplot(plot, aes(x = factor(mgcst18, labels = c('19, 21, 22, 23', '18')), y = ra)) +
  geom_boxplot(lwd = 0.25, outliers = F) +
  geom_jitter(width = 0.25, height = 0.1, size = 0.001, shape = 20) +
  scale_y_continuous(breaks = c(-6, -5, -4, -3, -2, -1, 0, 1), labels = c('0', '0.00001', '0.0001', '0.001', '0.01', '0.1', '1', '10')) +
  facet_wrap(~bug, ncol = 4, scales = 'free_y') +
  xlab('mgCST') +
  ylab('Relative abundance %') +
  theme_light(base_size = 8) +
  theme(strip.text = ggtext::element_markdown(), strip.background = element_rect(fill = 'grey40'))
# limma_voom_5_ra



### differential abundance mgCST 20 versus other gardnerella mgCSTs, excluding 18

# restrict meta and counts to mgCSTs 19:23, make exposure variable (indicator of mgCST 20) in meta
meta_6 <- meta[meta$mgcst %in% c(20, 19, 21:23),]
meta_6$mgcst20 <- ifelse(meta_6$mgcst == 20, 1, 0)
# meta_6 should have 133 obs of 11 vars
counts_6 <- counts[counts$genomics_id %in% meta_6$genomics_id,]
# counts_6 should have 133 obs of 252 vars

d.m <- reshape2::melt(counts_6, id.vars = "genomics_id", variable.name = "taxon", value.name = "count", na.rm = T)
d.m <- left_join(d.m, meta_6)
d.m$subject_id <- factor(d.m$subject_id)
d.m$mgcst20 <- factor(d.m$mgcst20, levels = c(0, 1), labels = c('other', '20'))
# d.m should have 33383 obs of 13 vars

the.data <- d.m
samples.x.taxon <- the.data[the.data$count > 0,] %>% dplyr::group_by(taxon, mgcst20) %>% dplyr::summarise(nSamples=length(unique(genomics_id)))
# samples.x.taxon should have 502 obs of 3 vars

samples.x.taxon.df <- reshape2::dcast(samples.x.taxon, taxon ~ mgcst20, value.var = "nSamples")
samples.x.taxon.df[is.na(samples.x.taxon.df)] <- 0
samples.x.taxon.df$total <- samples.x.taxon.df$other + samples.x.taxon.df$'20'
# samples.x.taxon.df should have 251 obs of 4 vars

c <- reshape2::dcast(d.m, taxon~genomics_id, value.var = "count", fun.aggregate = sum, fill = 0)
rownames(c) <- c$taxon
c <- c[-1]
c <- c[, colSums(c) > 0]
c <- c[rowSums(c) > 0,]
c <- as.matrix(as.data.frame(round(c)))
# c should be num [1:251, 1:133]

meta_6.sym <- meta_6
meta_6.sym$genomics_id <- factor(meta_6.sym$genomics_id, levels = colnames(c))
meta_6.sym <- meta_6.sym[order(meta_6.sym$genomics_id),]
meta_6.sym$mgcst20 <- factor(meta_6.sym$mgcst20, levels = c(0, 1), labels = c('other', '20'))
# meta_6.sym should have 133 obs of 11 vars

design <- model.matrix(~meta_6.sym$mgcst20 + meta_6.sym$age_bin + meta_6.sym$metro_v + meta_6.sym$condom30_any_never)
# design should be num [1:133, 1:6]
obj.sym <- DESeqDataSetFromMatrix(countData = c, colData = meta_6.sym, design = design)
obj.sym$mgcst20 <- relevel(obj.sym$mgcst20, ref = 'other')
# obj.sym should be formal class DESeqDataSet

# Normalize the count data to account for differences in sequencing depth across samples. The type="poscounts" option is used when there are many zero counts, which can be common in sparse datasets.
obj.sym = estimateSizeFactors(obj.sym, type = 'poscounts')
# obj.sym should be formal class DESeqDataSet

# Estimates the dispersion parameter for each gene, which is crucial for modeling the variability in count data. The fitType="local" option fits a local regression to the dispersion estimates, which can be more flexible and accurate for certain datasets.
obj.sym = estimateDispersions(obj.sym, fitType = 'local')
# obj.sym should be large DESeqDataSet

# limma + voom
# Extract normalized counts from the DESeq2 object and creates a DGEList object for use with limma.
nc <- counts(obj.sym, normalized = T)
# nc should be num [1:251, 1:133]

# Transform the count data to log2-counts per million (logCPM) and estimates the mean-variance relationship. The block=subject_id argument accounts for repeated measures.
v <- voom(nc, design, plot = T, block = meta_6.sym$subject_id)
# v should be formal class EList

# Estimate the correlation between repeated measures or within blocks, which is used to adjust the linear model for these dependencies.
cor <- duplicateCorrelation(nc, design, block = meta_6.sym$subject_id)
# cor should be list of 3

# Fit a linear model to normalized data. 
fit_repeat <- lmFit(v, design, block = meta_6.sym$subject_id, correlation = cor$consensus.correlation)
# fit_repeat should be formal class MArrayLM

#  Apply empirical Bayes moderation to the standard errors of the estimated coefficients.
tmp <- eBayes(fit_repeat)
tmp$coef <- fit_repeat$coefficients[, 'meta_6.sym$mgcst2020']
tmp$OR <- exp(tmp$coef)
# tmp should be formal class MArrayLM
top.table <- topTable(tmp, coef = 'meta_6.sym$mgcst2020', n = Inf, confint = T)
top.table$SE <- top.table$logFC / top.table$t
top.table$taxon <- rownames(top.table)
top.table$nSamples <- samples.x.taxon.df$total[match(top.table$taxon, samples.x.taxon.df$taxon)]
top.table$label <-top.table$taxon
top.table$label <- gsub('\\_', ' ', top.table$label)
top.table$label <- gsub('nc ', '', top.table$label)
top.table$label[top.table$adj.P.Val >= 0.05] <- ''
top.table$label[top.table$label  == 'Gardnerella leopoldii swidsinskii'] <- 'Gardnerella leopoldii subsp. swidsinskii'
# top.table should have 251 obs of 12 vars

sig_05_20 <- top.table$taxon[top.table$adj.P.Val < 0.05]
# sig_05_20 should have 8 elements
sig_05_20_enrich <- top.table$taxon[top.table$adj.P.Val < 0.05 & top.table$logFC > 0]
# sig_05_20_enrich should have 4 elements

# volcano plot -- in figure 6
limma_voom_6 <- ggplot(top.table, aes(x = logFC, y = -log10(adj.P.Val), label = label)) +
  geom_point(size = 0.1) +
  ggrepel::geom_text_repel(fontface = 'italic', size = 1.9, segment.size = 0.2, max.overlaps = 1000, force = 13, min.segment.length = 0, ylim = c((-log10(0.05)), 4)) +
  xlab(expression(paste(log[2], '(relative abundance ratio)'))) +
  ylab(expression(paste('-', log[10], '(BH-adjusted p)'))) +
  geom_vline(xintercept = 0, linetype = 'dashed', linewidth = 0.2) +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', linewidth = 0.4) +
  theme_bw() +
  theme(text = element_text(size = 10),
        legend.position = 'bottom')
# limma_voom_6

# box + dot plot of relative abundances of sig results -- in supplemental figure 5
tax_05 <- top.table$taxon[top.table$adj.P.Val < 0.05]
tax_05 <- gsub('nc_', '', tax_05)
# tax_05 should be 8 long
plot <- index[!is.na(index$mgcst) & !is.na(index$condom30_any_never) & index$mgcst %in% c(20, 19, 21:23), 
              colnames(index) %in% c('genomics_id', 'mgcst', tax_05)]
plot$mgcst20 <- ifelse(plot$mgcst == 20, 1, 0)
plot <- plot[, colnames(plot) != 'mgcst']
plot <- reshape2::melt(plot,
                       id.vars = c('genomics_id', 'mgcst20'),
                       measure.vars = colnames(plot)[colnames(plot) %!in% c('genomics_id', 'mgcst20')])
plot <- plot %>% dplyr::rename(bug = variable,
                               ra = value)
plot$bug <- factor(plot$bug, levels = unique(as.character(plot$bug))[order(unique(as.character(plot$bug)))],
                   labels = c('<i>Corynebacterium pyruviciproducens</i>',
                              '<i>Fannyhessea</i> spNov3',
                              '<i>Gardnerella leopoldii</i><br>subsp. <i>swidsinskii</i>',
                              '<i>Gardnerella massiliensis</i>',
                              '<i>Gardnerella piotii</i>',
                              '<i>Gardnerella vaginalis</i>',
                              '<i>Sneathia sanguinegens</i>',
                              '<i>Trichomonas vaginalis</i>'))
# going to manually log transform the data to retain 0s
plot$ra <- 100*plot$ra
plot$ra[plot$ra > 0] <- log10(plot$ra[plot$ra > 0])
min(plot$ra)
plot$ra[plot$ra == 0] <- -5
# plot should have 1064 obs of 4 vars

limma_voom_6_ra <- ggplot(plot, aes(x = factor(mgcst20, labels = c('19, 21, 22, 23', '20')), y = ra)) +
  geom_boxplot(lwd = 0.25, outliers = F) +
  geom_jitter(width = 0.25, height = 0.1, size = 0.001, shape = 20) +
  scale_y_continuous(breaks = c(-6, -5, -4, -3, -2, -1, 0, 1), labels = c('0', '0.00001', '0.0001', '0.001', '0.01', '0.1', '1', '10')) +
  facet_wrap(~bug, ncol = 4, scales = 'free_y') +
  xlab('mgCST') +
  ylab('Relative abundance %') +
  theme_light(base_size = 8) +
  theme(strip.text = ggtext::element_markdown(), strip.background = element_rect(fill = 'grey40'))
# limma_voom_6_ra

# check overlap between taxa enriched in mgCST 20 and mgCST 18
sum(sig_05_18_enrich %in% sig_05_20_enrich) # 0

# check overlap between taxa enriched in mgCST 20 and at persistence index visits
sum(sig_01_persist_enrich %in% sig_05_20_enrich) # 3
sig_01_persist_enrich[sig_01_persist_enrich %in% sig_05_20_enrich]





