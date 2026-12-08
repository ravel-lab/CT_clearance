#!/usr/bin/python
import pandas as pd 
import sys
import numpy as np

#importing the datafile
# I changed sep from "\t" tp "," because length-added compiled summary file is .csv
data = pd.read_csv(sys.argv[1],sep=",")
loris = ['MAG02769_1433_3','MAG02769_1330_3','MAG02769_1640_1','MAG02769_1513_2','MAG02769_1891_2','MAG02769_1431_1','MAG02769_2015_2','MAG02769_2163_2','MAG02769_2153_1','MAG02769_1924_1','MAG02769_2140_1','MAG02769_2125_1','MAG02769_1707_2','MAG02769_1155_2','MAG02769_1226_2','MAG02769_1587_3','MAG02769_1407_1','MAG02769_0400_1','MAG02769_1850_1','MAG02769_1200_2','MAG02769_2063_1','MAG02769_0611_3','MAG02769_1762_1','MAG02769_2111_1','MAG02769_1789_1','MAG02778_0605_1','MAG08141_1300_2','MAG02769_0682_1','MAG02769_0948_6','MAG02769_1580_1','MAG02769_1187_3','MAG02769_1356_1','MAG02769_2016_2','MAG02769_1418_1','MAG02769_1212_1','MAG02769_0513_9','MAG02778_0605_2','MAG02769_1155_3','MAG02769_1247_2','MG0374_0285_6','MAG02769_0648_1','MAG02769_2099_1','MAG02769_1984_1','MAG02769_1218_2','MAG02769_1513_1','MAG02769_1996_3','MAG02769_1272_1','MAG02769_0793_1','MAG02769_1130_1','MAG02769_0387_5','MAG02769_0770_5','MAG02769_1416_1','MAG02769_0845_3','MAG02778_1126_1','MAG02769_0978_1','MAG02769_0756_1','MAG02769_1155_1','MAG02769_2086_1','MAG02769_1701_1','MAG02769_1337_1','MAG02769_0334_2','MAG02778_1066_1','MG0374_0230_5','MAG02769_0592_6','MAG02769_0343_17','MAG02769_0845_1','MAG02769_1811_2','MAG02769_1996_2','MAG02769_1017_3','MAG02769_1131_3','MAG02769_1509_2','MAG02778_0926_2','MAG02769_1395_3','MAG02769_1542_3','MAG02769_0316_11','MAG02769_0195_9','MAG02769_0548_4','MAG02769_2086_2','MAG02769_0910_4','MAG02769_1377_2','MAG02769_0514_2','MAG02769_0869_5','MAG02769_1744_1','MAG02769_0809_2','MAG02769_1234_3','MAG02769_0548_9','MAG02769_0787_2','MAG02769_1870_1','MAG02769_2045_1','MAG02769_1055_1','MAG02769_1728_1','MAG02769_0404_2','MAG02769_0820_4','MAG02769_1852_3','MAG02769_2118_2','MAG02769_0845_5','MAG02769_0223_4','MAG02769_1455_1','MAG02769_1313_1','MAG02769_0924_4','MAG02769_1888_1','MAG02769_0520_2']
data = data[~data['Gene'].isin(loris)]
#dividing each gene's read counts by its legnth, to correct
# I changed 'Length' to 'Len' according to colnames in length-added compiled summary file
glcorr_data = data[data.columns[4:]].div(data['Len'],axis=0)

data = pd.concat([data[data.columns[0:4]],glcorr_data],axis=1)
data = data[data['Cat']!='MultiGenera']
data = data[data['Cat'].notna()]
# I changed 'Length' to 'Len' according to colnames in length-added compiled summary file
data = data.drop(['Cat','Len','Gene'],axis=1)

data_taxa = data.groupby('Taxa').sum()

data_taxa_rel = data_taxa.div(data_taxa.sum(axis=0),axis=1)

data_taxa_rel = data_taxa_rel.reset_index()

data_taxa_rel['taxa_abundance'] = data_taxa_rel.sum(axis=1)
data_taxa_rel = data_taxa_rel.sort_values(by=["taxa_abundance"],ascending=False)
data_taxa_rel = data_taxa_rel.drop(['taxa_abundance'],axis=1)
data_taxa_rel.to_csv(sys.argv[2],sep=",",index=None)
