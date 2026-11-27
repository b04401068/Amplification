import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pickle
import pandas as pd
import numpy as np

#import sys
#sys.path.insert(0, './utility/')

def save_obj( data, name ):
    with open(name,'wb') as f:
        pickle.dump(data, f, protocol=pickle.HIGHEST_PROTOCOL);


def load_obj( name ):
    with open(name,'rb') as f:
        return pickle.load(f);

import pandas as pd
import numpy as np
from scipy import stats

###############################################################
#CNA and mRNA
###############################################################
study = pd.read_csv('../data/study_breast.tsv',sep = '\t', index_col = 0)
study = study.loc[ study.loc[:,'select'] == 1,:]
print(study)
for i in study.loc[:,'studyId']:
    print(i)
    cna = pd.read_csv('../data/R_data/'+i+'_cna.tsv', sep = '\t', index_col = 0)
    print(cna)
    cna.to_pickle('../data/'+i+'_cna.pkl')
    try:
        mRNA = pd.read_csv('../data/R_data/'+i+'_mRNA.tsv', sep = '\t', index_col = 0)
        print(mRNA)
        mRNA.to_pickle('../data/'+i+'_mRNA.pkl')
    except:
        print('no mRNA')
#'''

study = pd.read_csv('../data/study_breast.tsv',sep = '\t', index_col = 0)
study = study.loc[ study.loc[:,'select'] == 1,:]
print(study)
cna_all = []
mRNA_all = []
for i in study.loc[:,'studyId']:
    print(i)
    cna = pd.read_pickle('../data/'+i+'_cna.pkl')
    cna = cna.drop(columns = ['group','group_name'])
    cna_all.append(cna)
    try:
        mRNA = pd.read_pickle('../data/'+i+'_mRNA.pkl')
        mRNA = mRNA.drop(columns = ['group','group_name'])
        if i == 'brca_mbcproject_2022':
            mRNA = mRNA.reindex(index = cna.index)
        mRNA_all.append(mRNA)
    except:
        print('no mRNA')
cna_all = pd.concat(cna_all, axis = 1)
print(cna_all)
cna_all.to_pickle('../data/cna_all.pkl')
mRNA_all = pd.concat(mRNA_all, axis = 1)
print(mRNA_all)
mRNA_all.to_pickle('../data/mRNA_all.pkl')
#'''

#remove NA for furthur processing
cna = pd.read_pickle('../data/cna_all.pkl')
print(cna)
mrna = pd.read_pickle('../data/mRNA_all.pkl')
cnacnt = cna.isna().mean(axis = 1)
cna = cna.loc[cnacnt<=0.2,:]
print(cna)
mrna = mrna.reindex(index = cna.index)
print(mrna)
cna.to_pickle('../data/cna_all_na_filter.pkl')
mrna.to_pickle('../data/mrna_all_na_filter.pkl')
#'''

cna = pd.read_pickle('../data/cna_all_na_filter.pkl')
mrna = pd.read_pickle('../data/mrna_all_na_filter.pkl')
from scipy import stats
result = pd.DataFrame(np.nan, index=cna.index, columns = ['spearman_r','spearman_p','pearson_r','pearson_p'])
for i in cna.index:
    a = cna.loc[[i],:].T
    b = mrna.loc[[i],:].T
    tmp = pd.concat([a,b], axis = 1)
    tmp = tmp.dropna( how = 'any')
    if len(tmp) > 0:
        result.loc[i,'spearman_r'], result.loc[i,'spearman_p'] = stats.spearmanr( tmp.iloc[:,0], tmp.iloc[:,1])
        result.loc[i,'pearson_r'], result.loc[i,'pearson_p'] = stats.pearsonr( tmp.iloc[:,0], tmp.iloc[:,1])
print(result)
result.to_pickle('../data/cor_cna_mrna.pkl')
#'''

#generating the wilcoxon stat will also exceed the run time in code ocean, it runs for hours.
'''
# Load the data
cna = pd.read_pickle('../data/cna_all_na_filter.pkl')
mrna = pd.read_pickle('../data/mrna_all_na_filter.pkl')

# Initialize result DataFrame
result = pd.DataFrame(np.nan, index=cna.index, columns=['wilcoxon_stat', 'wilcoxon_p'])
result = pd.DataFrame(np.nan, index=cna.index, columns=['wilcoxon_stat', 'wilcoxon_p', 'wilcoxon_fdr'])

# Iterate through each gene (index = gene name)
for i in cna.index:
    a = cna.loc[[i], :].T  # CNA values for gene i
    b = mrna.loc[[i], :].T  # mRNA values for gene i

    tmp = pd.concat([a, b], axis=1)  # Combine into one DataFrame
    tmp.columns = ['cna', 'mrna']
    tmp = tmp.dropna(how='any')  # Drop rows with NA

    # Split into two groups: CNA == 2 vs CNA != 2
    group_2 = tmp[tmp['cna'] == 2]['mrna']
    group_other = tmp[tmp['cna'] != 2]['mrna']

    # Only run the test if both groups have enough samples
    if len(group_2) > 0 and len(group_other) > 0:
        stat, p = stats.ranksums(group_2, group_other)  # Wilcoxon rank-sum (Mann-Whitney U test)
        result.loc[i, 'wilcoxon_stat'] = stat
        result.loc[i, 'wilcoxon_p'] = p

# Save results
from statsmodels.stats.multitest import multipletests
valid_pvals = result['wilcoxon_p'].dropna()
rejected, pvals_corrected, _, _ = multipletests(valid_pvals, method='fdr_bh')
result.loc[valid_pvals.index, 'wilcoxon_fdr'] = pvals_corrected
print(result)
result.to_pickle('../data/wilcoxon_cna2_vs_other_mrna.pkl')
#'''

#clinical data cleaning
study = pd.read_csv('../data/study_breast.tsv',sep = '\t', index_col = 0)
study = study.loc[ study.loc[:,'select'] == 1,:]
print(study)
sample = []
for i in study.loc[:,'studyId']:
    print(i)
    clin = pd.read_csv('../data/'+i+'_clinical_data.tsv', sep = '\t', index_col = 'Sample ID')
    print(clin)
    if i == 'brca_igr_2015':
        tmp = clin.loc[:,['Study ID','Patient ID']]
        tmp.loc[:,'ER'] = np.nan
        tmp.loc[ clin.loc[:,'IHC-HER2'].str.contains('HR+'),'ER'] = 'Positive'
        tmp.loc[ clin.loc[:,'IHC-HER2'].str.contains('HR-'),'ER'] = 'Negative'
        tmp.loc[:,'HER2'] = np.nan
        tmp.loc[ clin.loc[:,'IHC-HER2'].str.contains('HER+'),'HER2'] = 'Positive'
        tmp.loc[ clin.loc[:,'IHC-HER2'].str.contains('HER-'),'HER2'] = 'Negative'
        tmp.loc[:,'TMB'] = clin.loc[:,'TMB (nonsynonymous)']
        #tmp.loc[:,'Metastasis'] = True
        sample.append(tmp)
    if i == 'brca_cptac_2020':
        tmp = clin.loc[:,['Study ID','Patient ID','Age']]
        tmp.loc[:,'ER'] = clin.loc[:,'ER Updated Clinical Status']
        tmp.loc[:,'HER2'] = clin.loc[:,'ERBB2 Updated Clinical Status']
        tmp.loc[ clin.loc[:,'TNBC Updated Clinical Status'] == 'Positive', 'ER'] = 'Negative'
        tmp.loc[ clin.loc[:,'TNBC Updated Clinical Status'] == 'Positive', 'HER2'] = 'Negative'
        tmp.loc[:,'TMB'] = clin.loc[:,'TMB (nonsynonymous)']
        tmp.loc[:,'stage'] = clin.loc[:,'Tumor Stage']
        tmp.loc[tmp.loc[:,'stage'].str.contains('Stage III').fillna(False),'stage'] = 3
        tmp.loc[tmp.loc[:,'stage'].str.contains('Stage II').fillna(False),'stage'] = 2
        tmp.loc[tmp.loc[:,'stage'].str.contains('Stage I').fillna(False),'stage'] = 1
        tmp.loc[clin.loc[:,'Tumor Stage'].isna(),'stage'] = np.nan
        sample.append(tmp)
    if i == 'brca_mbcproject_2022':
        tmp = clin.loc[:,['Study ID','Patient ID']]
        age = clin.loc[:,'MedR Age at Diagnosis'].str.split('-',expand = True)
        age.iloc[age.iloc[:,0].str.contains('<').fillna(False),0] = '21'
        age = age.astype(float)
        tmp.loc[:,'Age'] = age.iloc[:,0]+2
        if False:
            check = clin.loc[['RP-1156_MBCProject_07t2uAFn_BLOOD_P_v2_Exome'],:]
            j = 0
            while j < len(check.columns):
                print(check.iloc[:,j:j+50].T)
                j = j + 50
        tmp.loc[:,'ER'] = clin.loc[:,'PATH Estrogen Receptor Status']
        need_sub = (tmp.loc[:,'ER'] != 'POSITIVE') & (tmp.loc[:,'ER'] != 'NEGATIVE')
        tmp.loc[ need_sub ,'ER'] = clin.loc[ need_sub, 'MedR Diagnostic ER Status']
        need_sub = (tmp.loc[:,'ER'] != 'POSITIVE') & (tmp.loc[:,'ER'] != 'NEGATIVE')
        tmp.loc[:,'ER'] = tmp.loc[:,'ER'].replace('POSITIVE','Positive')
        tmp.loc[:,'ER'] = tmp.loc[:,'ER'].replace('NEGATIVE','Negative')
        tmp.loc[need_sub,'ER'] = np.nan
        tmp.loc[:,'HER2'] = clin.loc[:,'PATH HER2 Status']
        tmp.loc[ tmp.loc[:,'HER2'] == 'EQUIVOCAL', 'HER2'] = 'NEGATIVE'
        need_sub = (tmp.loc[:,'HER2'] != 'POSITIVE') & (tmp.loc[:,'HER2'] != 'NEGATIVE')
        tmp.loc[ need_sub ,'HER2'] = clin.loc[ need_sub, 'MedR Diagnostic HER2 Status']
        tmp.loc[ tmp.loc[:,'HER2'] == 'EQUIVOCAL', 'HER2'] = 'NEGATIVE'
        need_sub = (tmp.loc[:,'HER2'] != 'POSITIVE') & (tmp.loc[:,'HER2'] != 'NEGATIVE')
        tmp.loc[:,'HER2'] = tmp.loc[:,'HER2'].replace('POSITIVE','Positive')
        tmp.loc[:,'HER2'] = tmp.loc[:,'HER2'].replace('NEGATIVE','Negative')
        tmp.loc[need_sub,'HER2'] = np.nan
        tmp.loc[:,'Grade'] = clin.loc[:,'PATH Sample Grade']
        tmp.loc[tmp.loc[:,'Grade'].str.contains('III').fillna(False),'Grade'] = 3
        tmp.loc[tmp.loc[:,'Grade'].str.contains('II').fillna(False),'Grade'] = 2
        tmp.loc[tmp.loc[:,'Grade'].str.contains('I').fillna(False),'Grade'] = 1
        need_sub = ~tmp.loc[:,'Grade'].isin([1,2,3])
        tmp.loc[ need_sub,'Grade'] = clin.loc[need_sub, 'MedR Diagnostic Grade'] 
        tmp.loc[tmp.loc[:,'Grade'].str.contains('III').fillna(False),'Grade'] = 3
        tmp.loc[tmp.loc[:,'Grade'].str.contains('II').fillna(False),'Grade'] = 2
        tmp.loc[tmp.loc[:,'Grade'].str.contains('I').fillna(False),'Grade'] = 1
        need_sub = ~tmp.loc[:,'Grade'].isin([1,2,3])
        tmp.loc[need_sub,'Grade'] = np.nan
        tmp.loc[:,'TMB'] = clin.loc[:,'TMB (nonsynonymous)']
        tmp.loc[:,'stage'] = clin.loc[:,'MedR Stage at Diagnosis']
        tmp.loc[tmp.loc[:,'stage'].str.contains('3'),'stage'] = 3
        tmp.loc[tmp.loc[:,'stage'].str.contains('2').fillna(False),'stage'] = 2
        tmp.loc[tmp.loc[:,'stage'].str.contains('1').fillna(False),'stage'] = 1
        tmp.loc[tmp.loc[:,'stage'].str.contains('4').fillna(False),'stage'] = 4
        tmp.loc[~tmp.loc[:,'stage'].isin([1,2,3,4]),'stage'] = np.nan
        tmp.loc[:,'Histology'] = clin.loc[:,'PATH Sample Histology']
        need_sub = tmp.loc[:,'Histology'] == 'N/A_BLOOD_SAMPLE'
        tmp.loc[need_sub,'Histology'] = clin.loc[need_sub,'MedR Diagnostic Histology']
        tmp.loc[ (tmp.loc[:,'Histology'] == 'ABSTRACTION_PENDING') | (tmp.loc[:,'Histology'] == 'NOT_FOUND_IN_RECORD'),'Histology'] = np.nan 
        print(tmp.loc[:,'Histology'].value_counts())
        sample.append(tmp)
    if i == 'brca_tcga':
        tmp = clin.loc[:,['Study ID','Patient ID']]
        tmp.loc[:,'Age'] = clin.loc[:,'Diagnosis Age']
        tmp.loc[:,'ER'] = clin.loc[:,'ER Status By IHC']
        tmp.loc[:,'HER2'] = clin.loc[:,'HER2 fish status']
        need_sub = (tmp.loc[:,'HER2'] != 'Positive') & (tmp.loc[:,'HER2'] != 'Negative')
        tmp.loc[ need_sub, 'HER2'] = clin.loc[ need_sub, 'HER2 ihc score']
        tmp.loc[ tmp.loc[:,'HER2'] == 3, 'HER2'] = 'Positive'
        tmp.loc[ (tmp.loc[:,'HER2'] == 2) | (tmp.loc[:,'HER2'] == 1), 'HER2'] = 'Negative'
        need_sub = (tmp.loc[:,'HER2'] != 'Positive') & (tmp.loc[:,'HER2'] != 'Negative')
        tmp.loc[ need_sub, 'HER2'] = clin.loc[ need_sub, 'IHC-HER2']
        tmp.loc[ tmp.loc[:,'HER2'] == 'EQUIVOCAL','HER2'] = 'Negative'
        print(tmp.loc[:,'HER2'].value_counts())
        tmp.loc[:,'stage'] = clin.loc[:,'Neoplasm Disease Stage American Joint Committee on Cancer Code']
        tmp.loc[tmp.loc[:,'stage'].str.contains('Stage IV').fillna(False),'stage'] = 4
        tmp.loc[tmp.loc[:,'stage'].str.contains('Stage III').fillna(False),'stage'] = 3
        tmp.loc[tmp.loc[:,'stage'].str.contains('Stage II').fillna(False),'stage'] = 2
        tmp.loc[tmp.loc[:,'stage'].str.contains('Stage I').fillna(False),'stage'] = 1
        tmp.loc[~tmp.loc[:,'stage'].isin([1,2,3,4]),'stage'] = np.nan
        tmp.loc[:,'TMB'] = clin.loc[:,'TMB (nonsynonymous)']
        tmp.loc[:,'Histology'] = clin.loc[:,'Neoplasm Histologic Type Name']
        tmp.loc[:,'Histology'] = tmp.loc[:,'Histology'].str.replace('Infiltrating Lobular Carcinoma','ILC')
        tmp.loc[:,'Histology'] = tmp.loc[:,'Histology'].str.replace('Infiltrating Ductal Carcinoma','IDC')
        print(tmp.loc[:,'Histology'].value_counts())
        sample.append(tmp)
    if i == 'brca_metabric':
        tmp = clin.loc[:,['Study ID','Patient ID']]
        tmp.loc[:,'Age'] = clin.loc[:,'Age at Diagnosis']
        tmp.loc[:,'ER'] = clin.loc[:,'ER Status']
        tmp.loc[:,'HER2'] = clin.loc[:,'HER2 Status']
        tmp.loc[:,'stage'] = clin.loc[:,'Tumor Stage']
        tmp.loc[~tmp.loc[:,'stage'].isin([1,2,3,4]),'stage'] = np.nan
        print(tmp.loc[:,'stage'].value_counts())
        tmp.loc[:,'TMB'] = clin.loc[:,'TMB (nonsynonymous)']
        tmp.loc[:,'Histology'] = clin.loc[:,'Oncotree Code']
        tmp.loc[tmp.loc[:,'Histology'] == 'BRCA','Histology'] = np.nan
        tmp.loc[:,'Grade'] = clin.loc[:,'Neoplasm Histologic Grade']
        sample.append(tmp)
#tcga = pd.read_csv('../data/brca_tcga_pub_clinical_data.tsv', sep = '\t', index_col = 2)
sample = pd.concat(sample, axis = 0)
sample.loc[:,'molecular'] = np.nan
sample.loc[ sample.loc[:,'HER2'] == 'Positive', 'molecular'] = 'HER2+'
need_sub = sample.loc[:,'molecular'].isna()
sample.loc[ (sample.loc[:,'ER'] == 'Positive')&need_sub, 'molecular'] = 'ER+'
need_sub = sample.loc[:,'molecular'].isna()
sample.loc[ (sample.loc[:,'ER'] == 'Negative')&need_sub, 'molecular'] = 'TNBC'
need_sub = (sample.loc[:,'Histology'] != 'ILC')&(sample.loc[:,'Histology'] != 'IDC')&(~sample.loc[:,'Histology'].isna())
sample.loc[need_sub,'Histology'] = 'other'
print(sample.loc[:,'Histology'].value_counts())
print(sample.loc[:,'molecular'].value_counts())
print(sample)
sample.to_pickle('../data/clinical_info_0623.pkl')
#'''

#subtype chi/fisher exact, just fisher
#this will also run for hours.
'''
from scipy import stats
cna = pd.read_pickle('../data/cna_all_na_filter.pkl')
sample = pd.read_pickle('../data/clinical_info_0623.pkl')
cna = cna.T
cna.index = cna.index.str.replace('.','-')
sample = sample.reindex(index = cna.index)
sample = sample.loc[ ~sample.loc[:,'molecular'].isna(),:]
cna = cna.reindex(index = sample.index)
stat = ['amp_freq','amp_p','del_freq','del_p']
#stat = ['amp_freq','amp_p']
col = []
for i in ['ER+','HER2+','TNBC']:
    for j in stat:
        col.append( i+'_'+j)
result = pd.DataFrame(np.nan, index = cna.columns, columns = col)
pos = []
pos_num = []
for i in ['ER+','HER2+','TNBC']:
    positive = sample.loc[:,'molecular'] == i
    pos.append(positive)
    pos_num.append(positive.sum())
print(pos_num)
molecular = ['ER+','HER2+','TNBC']
total_num = len(cna.index)
for i in cna.columns:
    amp = cna.loc[:,i] >= 2 
    de = cna.loc[:,i] <= -2
    amp_num = amp.sum()
    de_num = de.sum()
    for j in range(3):
        a = (amp&pos[j]).sum()
        result.loc[ i, molecular[j]+'_amp_freq'] = a/pos_num[j]
        b = pos_num[j]-a
        c = amp_num-a
        d = total_num-amp_num-pos_num[j]+a
        test_tab = [[a,b],[c,d]]
        res = stats.fisher_exact(test_tab)
        result.loc[i,molecular[j]+'_amp_p'] = res.pvalue
        a = (de&pos[j]).sum()
        result.loc[ i, molecular[j]+'_del_freq'] = a/pos_num[j]
        b = pos_num[j]-a
        c = de_num-a
        d = total_num-de_num-pos_num[j]+a
        test_tab = [[a,b],[c,d]]
        res = stats.fisher_exact(test_tab)
        result.loc[i,molecular[j]+'_del_p'] = res.pvalue
print(result)
result.to_pickle('../data/cna_subtype_freq_stat_fisher.pkl')
#'''

#FDR correction
from scipy import stats
cna = pd.read_pickle('../data/cna_all_na_filter.pkl')
sample = pd.read_pickle('../data/clinical_info_0623.pkl')
cna = cna.T
cna.index = cna.index.str.replace('.','-')
sample = sample.reindex(index = cna.index)
sample = sample.loc[ ~sample.loc[:,'molecular'].isna(),:]
cna = cna.reindex(index = sample.index)
result = pd.read_pickle('../data/cna_subtype_freq_stat_fisher.pkl')
cna_anno = ['amp','del']
molecular =  ['ER+','HER2+','TNBC']
import statsmodels.stats.multitest as stat
for i in ['ER+','HER2+','TNBC']:
    for j in cna_anno:
        tmp = result.loc[:,i+'_'+j+'_p']
        result.loc[:,i+'_'+j+'_FDR'] = np.nan
        reject, correct, _ , _ = stat.multipletests(tmp, method = 'fdr_bh')
        result.loc[:,i+'_'+j+'_FDR'] = correct
print(result)
result.to_pickle('../data/cna_subtype_freq_stat_FDR_fisher.pkl')
result.to_pickle('../results/cna_subtype_freq_stat_FDR_fisher.pkl')
#'''

#this is exporting to R_file, which i have deposited.
'''
from scipy import stats

cnaall = pd.read_csv('../data/R_data/CNA_freq.csv', index_col = 0)
cnaall.columns = ['All_amp_freq','All_del_freq']
cna = pd.read_pickle('../data/cna_all_na_filter.pkl')
sample = pd.read_pickle('../data/clinical_info_0623.pkl')
cna = cna.T
cna.index = cna.index.str.replace('.','-')
sample = sample.reindex(index = cna.index)
sample = sample.loc[ ~sample.loc[:,'molecular'].isna(),:]
cna = cna.reindex(index = sample.index)
result = pd.read_pickle('../data/cna_subtype_freq_stat_fisher.pkl')
cna_anno = ['amp','del']
molecular =  ['ER+','HER2+','TNBC']
result = pd.read_pickle('../data/cna_subtype_freq_stat_FDR_fisher.pkl')
result.index.name = 'gene'
result = pd.concat([result, cnaall], axis = 1)
print(result)
result.to_csv('../data/R_data/CNA_freq_subtype_fisher.csv')
for i in molecular:
    for j in cna_anno:
        tmp = result.loc[:,i+'_'+j+'_FDR']
        print(tmp.loc[tmp<0.0001])
        print(result.loc[ tmp < 0.0001, i+'_'+j+'_freq'])
        #tmp = result.loc[:,i+'_'+j+'_freq']
        #print(result.loc[ tmp > 0.2, i+'_'+j+'_FDR'])
#'''

#differential expression results summary
#select normal tissue to compare (more vital organs)
tissue_sel = ['Lung','Bladder','Blood_Vessel','Skin','Esophagus','Small_Intestine','Thyroid','Kidney','Muscle','Spleen','Liver','Stomach','Pituitary','Brain','Pancreas','Blood','Nerve','Prostate','Colon','Adrenal_gland','Heart']
t = pd.DataFrame(np.nan, index = sorted(tissue_sel), columns = ['tmp'])
t.to_csv('../data/tissue_selected.csv')
sorted(tissue_sel)
#'''

#retreive differential expression results
import os
import pandas as pd

sample = pd.read_csv('../data/R_data/normal_tissue_info_gdc.tsv', sep = '\t', index_col = 0)
# === Parameters ===
deseq_dir = '../data/R_data/deseq'
threshold = 1.0  # Modify this threshold as needed

# === Load all DE files ===
combined_df_list = []
output = []
tissue_sel = ['Lung','Bladder','Blood_Vessel','Skin','Esophagus','Small_Intestine','Thyroid','Kidney','Muscle','Spleen','Liver','Stomach','Pituitary','Brain','Pancreas','Blood','Nerve','Prostate','Colon','Adrenal_gland','Heart']
for filename in os.listdir(deseq_dir):
    if filename.startswith("DE_") and filename.endswith("_vs_Breast_Cancer_gdc.csv"):
        tissue_name = filename.replace("DE_", "").replace("_vs_Breast_Cancer_gdc.csv", "")
        if tissue_name in tissue_sel:
            file_path = os.path.join(deseq_dir, filename)
            
            df = pd.read_csv(file_path, index_col = 0)
            df = df[['log2FoldChange', 'padj']].copy()
            df['gene'] = df.index  # assume gene names are row index
            df['log2FoldChange'] = -df['log2FoldChange']  # Flip the sign
            df['tissue'] = tissue_name
            
            combined_df_list.append(df)
            df_tmp = df.loc[:,['log2FoldChange','padj']]
            df_tmp.columns = [i+'_'+tissue_name for i in df_tmp.columns]
            output.append(df_tmp)

# Combine all data into one dataframe
combined_df = pd.concat(combined_df_list, ignore_index=True)
output = pd.concat(output, axis = 1)
print(output)

# === Pivot to per-gene summary ===
# Average log2FC per gene
avg_fc = combined_df.groupby('gene')['log2FoldChange'].mean().reset_index(name='avg_log2FoldChange')

# Count of tissues with significant FC above threshold
def count_sig_fc(df, threshold):
    return ((df['padj'] < 0.05) & (abs(df['log2FoldChange']) > threshold)).groupby(df['gene']).sum().rename('n_tissues_sig')

sig_counts = count_sig_fc(combined_df, threshold).reset_index()

# Merge summary
summary_df = avg_fc.merge(sig_counts, on='gene', how='left')
summary_df['n_tissues_sig'] = summary_df['n_tissues_sig'].fillna(0).astype(int)
summary_df.index = summary_df.loc[:,'gene']
summary_df = summary_df.drop(columns = ['gene'])
print(summary_df)
summary_df = pd.concat([summary_df, output], axis = 1)

# === Output ===
summary_df = summary_df.sort_values(by='avg_log2FoldChange', ascending=False)
print(summary_df)
summary_df.to_csv('../data/DE_summary_by_gene_gdc.csv')
summary_df.to_csv('../results/DE_summary_by_gene_gdc.csv')

print("Summary saved to 'DE_summary_by_gene_gdc.csv'")
#'''

#generate summary table
import os
import pandas as pd

sample = pd.read_csv('../data/R_data/normal_tissue_info_gdc.tsv', sep = '\t', index_col = 0)
# === Parameters ===
deseq_dir = '../data/R_data/deseq'
threshold = 1.0  # Modify this threshold as needed

# === Load all DE files ===
combined_df_list = []
output_f = []
output_p = []
tissue_sel = ['Lung','Bladder','Blood_Vessel','Skin','Esophagus','Small_Intestine','Thyroid','Kidney','Muscle','Spleen','Liver','Stomach','Pituitary','Brain','Pancreas','Blood','Nerve','Prostate','Colon','Adrenal_gland','Heart']
for filename in os.listdir(deseq_dir):
    if filename.startswith("DE_") and filename.endswith("_vs_Breast_Cancer_gdc.csv"):
        tissue_name = filename.replace("DE_", "").replace("_vs_Breast_Cancer_gdc.csv", "")
        if tissue_name in tissue_sel:
            file_path = os.path.join(deseq_dir, filename)
            
            df = pd.read_csv(file_path, index_col = 0)
            df = df[['log2FoldChange', 'padj']].copy()
            df['gene'] = df.index  # assume gene names are row index
            df['log2FoldChange'] = -df['log2FoldChange']  # Flip the sign
            df['tissue'] = tissue_name
            
            combined_df_list.append(df)
            df_tmp = df.loc[:,['log2FoldChange']]
            df_tmp.columns = [tissue_name]
            output_f.append(df_tmp)
            df_tmp = df.loc[:,['padj']]
            df_tmp.columns = [tissue_name]
            output_p.append(df_tmp)

# Combine all data into one dataframe
output_f = pd.concat(output_f, axis = 1)
output_p = pd.concat(output_p, axis = 1)
print(output_f)
print(output_p)
output_f.to_pickle('../data/DE_result_gdc_f.pkl')
output_p.to_pickle('../data/DE_result_gdc_p.pkl')
#'''

#summarization table generation, however, large files can't be store on code ocean
#these parts that generate summarization table can't be run
'''
freq = pd.read_csv('../data/R_data/CNA_freq_subtype_chromosome.tsv', index_col = 1, sep = '\t')
print(freq)
cor = pd.read_pickle('../data/cor_cna_mrna.pkl')
cor = cor.reindex(index = freq.index)
freq = pd.concat([freq,cor], axis = 1)
membrane = pd.read_csv('../data/subcell_location_Plasma.tsv', index_col = 0, sep = '\t')
wilcox = pd.read_pickle('../data/wilcoxon_cna2_vs_other_mrna.pkl')
wilcox = wilcox.loc[~wilcox.index.duplicated(),:]
freq = freq.loc[~freq.index.duplicated(),:]
print(wilcox)
freq = pd.concat([freq, wilcox], axis = 1)
#membrane = pd.read_csv('../data/uniprot_gprofiler.csv', index_col = 0, sep = ',')
if True:
    tmp_1 = pd.read_csv('../data/PDB/rcsb_pdb_0001-2500.csv', sep = ',')
    tmp_2 = pd.read_csv('../data/PDB/rcsb_pdb_2501-5000.csv', sep = ',')
    tmp_3 = pd.read_csv('../data/PDB/rcsb_pdb_5001-5383.csv', sep = ',')
    mem = [tmp_1, tmp_2, tmp_3]
    gene = []
    for i in mem:
        tmp = i.loc[:,['Polymer EntityData']]
        tmp = tmp.dropna( how = 'all')
        for j in tmp.index:
            ad = tmp.loc[j,'Polymer EntityData'].split(', ')
            gene.extend(ad)
    #print(gene)
#print(membrane)
#freq = freq.loc[freq.index.isin(membrane.loc[:,'name']),:]
#freq = freq.loc[freq.index.isin(membrane.index),:]
freq.loc[:,'memebrane_protein'] = 'No'
freq.loc[:,'plasma_protein'] = 'No'
freq.loc[freq.index.isin(gene),'membrane_protein'] = 'Yes'
freq.loc[freq.index.isin(membrane.index),'plasma_protein'] = 'Yes'
print(freq)
if False:
    molecular = ['All','ER+','HER2+','TNBC']
    #thres_freq = freq.loc['ERBB2','All_amp_freq']
    thres_freq = 0.15
    thres_cor = 0.2
    freq.loc[:,'sel'] = 0
    for i in molecular:
        if i == 'All':
            sel = freq.loc[ (freq.loc[:,i+'_amp_freq'] > thres_freq) & (freq.loc[:,'spearman_r'] > thres_cor),:]
            print(sel)
            freq.loc[sel.index,'sel'] = 1
            freq.loc[:,i] = 0
            freq.loc[sel.index,i] = 1
        else:
            sel = freq.loc[ (freq.loc[:,i+'_amp_freq'] > thres_freq) & (freq.loc[:,'spearman_r'] > thres_cor) & (freq.loc[:,i+'_amp_FDR'] < 0.0001)&(freq.loc[:,i+'_amp_freq']>freq.loc[:,'All_amp_freq']) ,:]
            print(sel)
            freq.loc[sel.index,'sel'] = 1
            freq.loc[:,i] = 0
            freq.loc[:,i] = 0
            freq.loc[sel.index,i] = 1
print(freq)
if True:
    freq.loc[:,'CommonEss'] = 0
    control = pd.read_csv('../Prioritization/data/23Q4/common_ess_2021.csv', sep = ',',  index_col = 0)
    freq.loc[ freq.index.isin(control.index),'CommonEss'] = 1
    control = pd.read_csv('../Prioritization/data/23Q4/CRISPRInferredCommonEssentials.csv', sep = ' ',  index_col = 0)
    freq.loc[ freq.index.isin(control.index),'CommonEss'] = 1
    control = pd.read_csv('../Prioritization/data/23Q4/AchillesCommonEssentialControls.csv', sep = ' ', index_col = 0)
    freq.loc[ freq.index.isin(control.index),'CommonEss'] = 1
if False:
    sample = pd.read_pickle('../Prioritization/data/sample.pkl')
    dep = pd.read_pickle('../Prioritization/data/ceres_dep.pkl')
    sample = sample.reindex( index = dep.index)
    sample = sample.loc[ sample.loc[:,'OncotreeLineage'] == 'Breast',:]
    sample = sample.loc[:, ['StrippedCellLineName','LegacyMolecularSubtype','LegacySubSubtype']]
    sample.loc['ACH-001065','LegacySubSubtype'] = 'HER2_pos'
    sample.loc['ACH-001419','LegacySubSubtype'] = 'HER2_pos'
    sample.loc['ACH-002179','LegacySubSubtype'] = 'HER2_pos'
    sample.loc['ACH-002399','LegacySubSubtype'] = 'HER2_pos'
    sample.loc['ACH-001820','LegacySubSubtype'] = 'TNBC'
    sample = sample.loc[ ~sample.loc[:,'LegacySubSubtype'].isna(),:]
    sample.loc[ sample.loc[:,'LegacySubSubtype'].str.contains('HER2pos'),'LegacySubSubtype'] = 'HER2_pos'
    sample.loc[ sample.loc[:,'LegacySubSubtype'] == 'ERneg_HER2neg','LegacySubSubtype'] = 'TNBC'
    sample.loc[ sample.loc[:,'LegacySubSubtype'] == 'ERpos_HER2neg','LegacySubSubtype'] = 'ER_pos'
    eff = pd.read_pickle('../Prioritization/data/ceres_dep.pkl')
    eff = eff.loc[:,eff.isna().sum() < len(eff.index) * 0.2]
    eff = eff.reindex(index = sample.index, columns = freq.index)
    print(eff)
    er = eff.loc[ sample.loc[:,'LegacySubSubtype'] == 'ER_pos',:]
    her = eff.loc[ sample.loc[:,'LegacySubSubtype'] == 'HER2_pos',:]
    tnbc = eff.loc[ sample.loc[:,'LegacySubSubtype'] == 'TNBC',:]
    freq.loc[:,'ER+_dep'] = er.mean()
    freq.loc[:,'HER2+_dep'] = her.mean()
    freq.loc[:,'TNBC_dep'] = tnbc.mean()
    freq.loc[:,'All_dep'] = eff.mean()
freq = freq.drop(columns = ['gene'])
print(freq)
freq.to_pickle('../data/summarization_large_table.pkl') 

#merge the table with differential expression results
exp = pd.read_pickle('../data/brca_tcga_mRNA_rsem.pkl')
exp = np.log2(exp+1)
print(exp)
exp.loc[:,'mean'] = exp.T.mean()
print(exp.loc[:,'mean'].quantile(0.5))
exp.loc[:,'mean_quantile'] = pd.qcut(exp.loc[:,'mean'], q = 4, labels = False) + 1
print(exp)
freq = pd.read_pickle('../data/summarization_large_table.pkl')
freq = pd.concat([freq, exp.loc[:,['mean','mean_quantile']]], axis = 1)
print(freq)
freq.to_pickle('../data/summarization_large_table_quantile.pkl')

hgnc = pd.read_csv('../data/hgnc-symbol-check.csv', index_col = 0)
print(hgnc)
df = pd.read_pickle('../data/summarization_large_table_quantile.pkl')
dup = hgnc.index.duplicated()
dup = hgnc.index[dup]
for i in hgnc.index:
    g = hgnc.loc[i,'Approved symbol']
    index = df.index.tolist()
    if (i in dup):
        if i in index:
            for gene in g:
                print(gene)
                if gene in index:
                    df.loc[gene,df.loc[ gene,:].isna()] = df.loc[i,df.loc[gene,:].isna()]
                else:
                    df.loc[gene,:] = df.loc[i,:]
            df = df.drop( index = [i])
    else:
        if g in index:
            df.loc[g,df.loc[ g,:].isna()] = df.loc[i,df.loc[g,:].isna()]
        else:
            df.loc[g,:] = df.loc[i,:]
        df = df.drop( index = [i])
print(df)
print(df.loc['NECTIN4',:])
df.to_pickle('../data/summarization_large_table_hgnc_quantile.pkl')

#fisher merge
import pandas as pd
import numpy as np

# 1. Load the core dataframes
df = pd.read_pickle('../data/summarization_large_table_quantile.pkl')
fisher_df = pd.read_pickle('../data/cna_subtype_freq_stat_FDR_fisher.pkl')

# 2. Add Fisher FDR metrics into the base dataframe before symbol mapping
fisher_cols = ['ER+_amp_FDR', 'HER2+_amp_FDR', 'TNBC_amp_FDR']
# Drop the columns from df if they already exist to prevent duplicate suffix errors
df = df.drop(columns=[col for col in fisher_cols if col in df.columns], errors='ignore')
df = df.join(fisher_df[fisher_cols], how='left')

# 3. Load and clean the HGNC Symbol Mapping file
hgnc = pd.read_csv('../data/hgnc-symbol-check.csv')
# Explicitly drop any rows that lack a valid raw input or approved target symbol
hgnc = hgnc.dropna(subset=[hgnc.columns[0], 'Approved symbol'])

# 4. Vectorized Mapping Engine
# Create a direct translation dictionary from the historical/input symbol to approved symbol
mapping_dict = dict(zip(hgnc.iloc[:, 0], hgnc['Approved symbol']))

# Reset index to treat the gene symbol as a regular column for manipulation
df = df.reset_index().rename(columns={'index': 'Input_Symbol'})

# Map to the new approved symbols. If a gene isn't in hgnc, it retains its original name.
df['Approved_Symbol'] = df['Input_Symbol'].map(mapping_dict).fillna(df['Input_Symbol'])

# 5. Resolve Overlaps / Fills Vectorially
# Group by the new Approved Symbol. If multiple old genes map to the same approved gene,
# 'first' keeps the earliest valid record, and `.bfill().ffill()` recovers missing values across rows.
df_clean = (
    df.groupby('Approved_Symbol')
    .apply(lambda g: g.bfill().ffill().iloc[0] if len(g) > 1 else g.iloc[0])
)

# Clean up structural tracking columns
if 'Input_Symbol' in df_clean.columns:
    df_clean = df_clean.drop(columns=['Input_Symbol'])

# 6. Verification & Export
print("--- Sample verification for NECTIN4 ---")
if 'NECTIN4' in df_clean.index:
    print(df_clean.loc['NECTIN4', :])
else:
    print("NECTIN4 not found in the processed table.")

# Save directly to the requested fisher target file
df_clean.to_pickle('../data/summarization_large_table_hgnc_quantile_fisher.pkl')
print("\nSuccessfully updated symbols and saved to: data/summarization_large_table_hgnc_quantile_fisher.pkl")
#'''

#retreive amplication targets
#Amp_1707 is derived from selecting from excel files of summarization large table
import pandas as pd
import numpy as np

# Load the dataset
df = pd.read_csv('../data/Amp_1707.txt', sep='\t', index_col = 0)

# 1. Select genes where 'sel' is 1
#df_filtered = df[df['sel'] == 1].copy()
df_filtered = df.copy()

# 2. Fill 'Finalist' NA values with 0
df_filtered['Finalist'] = df_filtered['Finalist'].fillna(0)

# 3. Create annotation column based on subtype prioritization
# Criteria: If only one subtype has exp_prioritize == 1, name it. 
# If more than one has 1, label as 'more'.
def annotate_subtype(row):
    subtypes = {
        'ER+': row['ER+_exp_prioritize'],
        'HER2+': row['HER2+_exp_prioritize'],
        'TNBC': row['TNBC_exp_prioritize']
    }
    
    # Identify which subtypes are active (value == 1)
    active_subtypes = [k for k, v in subtypes.items() if v == 1]
    
    if len(active_subtypes) == 1:
        return active_subtypes[0]
    elif len(active_subtypes) > 1:
        return 'shared'
    elif row['All_exp_prioritize'] == 1:
        return 'shared' # Or any default if no subtype is prioritized
    else:
        return 'None'

df_filtered['annotation'] = df_filtered.apply(annotate_subtype, axis=1)

# 4. Select columns needed for R
# Columns based on file structure: 'mean', 'avg_log2FoldChange', 'annotation', 'Finalist', 'gene_symbol'

output_cols = ['mean', 'avg_log2FoldChange', 'annotation', 'Finalist']
df_r_input = df_filtered[output_cols]
print(df_r_input)

# 5. Output to a txt file for R
df_r_input.to_csv('../data/R_data/gene_data_for_r_1707.txt', sep='\t')

print("Python processing complete. Output saved to 'gene_data_for_r.txt'.")
#'''

#go_plot
from gprofiler import GProfiler
gp = GProfiler( return_dataframe = True)
def identify_recurrent_amplicons(filepath, subtype, frequency_threshold=0.15, gap_limit=1000000):
    """
    Identifies recurrent amplicons from GISTIC gene-level data.
    
    Parameters:
    - filepath: Path to 'all_thresholded.by_genes.txt'
    - frequency_threshold: Minimum % of samples required to consider an amplicon 'recurrent' (default 5%)
    - gap_limit: Max distance (bp) between genes to be considered the same amplicon.
    """
    
    # 1. Load Data
    # GISTIC files usually have 'Gene Symbol' and 'Locus ID' as the first two columns
    df = filepath.copy()
    
    # 2. Calculate Amplification Frequency
    # We look specifically for the value '2'
    
    # 3. Filter for Recurrent Genes
    df.loc[:,'gene_symbol'] = df.index
    recurrent_genes = df
    if subtype != 'All':
        if True:
            if subtype == 'ER+':
                recurrent_genes = recurrent_genes[~((recurrent_genes.loc[:,'HER2+_freq_prioritize']==1)|(recurrent_genes.loc[:,'TNBC_freq_prioritize']==1))]
            if subtype == 'HER2+':
                recurrent_genes = recurrent_genes[~((recurrent_genes.loc[:,'ER+_freq_prioritize']==1)|(recurrent_genes.loc[:,'TNBC_freq_prioritize']==1))]
            if subtype == 'TNBC':
                recurrent_genes = recurrent_genes[~((recurrent_genes.loc[:,'HER2+_freq_prioritize']==1)|(recurrent_genes.loc[:,'ER+_freq_prioritize']==1))]
    recurrent_genes = recurrent_genes[recurrent_genes.loc[:,subtype+'_freq_prioritize'] == 1]
    subtype_col = f"{subtype}_amp_freq"    
    print(recurrent_genes)
    if recurrent_genes.empty:
        print("No genes met the frequency threshold.")
        return None

    # 4. Parse Genomic Coordinates
    # Sort by genomic position
    recurrent_genes = recurrent_genes.sort_values(['chromosome_name', 'start_position'])

    # 2. Calculate the gap (Current Start minus Previous End)
    # .shift() moves the 'End' column down by one row
    gap_distances = recurrent_genes['start_position'] - recurrent_genes['end_position'].shift()

    # 3. Define the break: 
    # New amplicon if chromosome changes OR if gap > 1MB
    recurrent_genes['Amplicon_ID'] = (
        (recurrent_genes['chromosome_name'] != recurrent_genes['chromosome_name'].shift()) | 
        (gap_distances > 1000000)
    ).cumsum()
    
    # 6. Identify Peak Genes (highest frequency in each cluster)
    results = []
    for amp_id, group in recurrent_genes.groupby('Amplicon_ID'):
        peak_gene = group.loc[group[subtype+'_amp_freq'].idxmax()]
        
        results.append({
            #'Amplicon_ID': amp_id,
            'Chrom': group['chromosome_name'].iloc[0],
            #'Start_Pos': group['start_position'].min(),
            #'End_Pos': group['end_position'].max(),
            'Peak_Gene': peak_gene['gene_symbol'],
            'Peak_Frequency': peak_gene[subtype_col],
            'Gene_Count': len(group),
            'All_Genes': ", ".join(group['gene_symbol'].tolist())
        })
        if False:
            print(", ".join(group['gene_symbol'].tolist()))
            result = gp.profile( organism = 'hsapiens', query = group['gene_symbol'].tolist(), sources = ['GO:MF','GO:CC','GO:BP'],  no_evidences = False, no_iea = True)
            leng = 0
            while len(result.index) > leng + 50:
                print(result.loc[ leng:leng+50,['name','p_value','intersections']])
                leng = leng + 50
            print(result.loc[ leng:leng+50,['name','p_value','intersections']])

    result = gp.profile( organism = 'hsapiens', query = recurrent_genes['gene_symbol'].tolist(), sources = ['GO:MF','GO:CC','GO:BP'],  no_evidences = False, no_iea = True)
    leng = 0
    while len(result.index) > leng + 50:
        print(result.loc[ leng:leng+50,['name','p_value','intersections']])
        leng = leng + 50
    print(result.loc[ leng:leng+50,['name','p_value','intersections']])
    df = result.copy()
    # keep top N terms
    TOP_N = 8   # reviewer sweet spot: 5–10
    #df = df.iloc[ [1,5,6,12,18,20],:]
    df = df.head(TOP_N)
    # add -log10(p)
    df['log10_p'] = -np.log10(df['p_value'])
    fig = plt.figure(figsize=(7, 5))
    import textwrap
    def wrap_go_terms(term, width=35):
        return "\n".join(textwrap.wrap(term, width=width))
    df['name'] = df['name'].apply(wrap_go_terms)
    sns.scatterplot(
        data=df,
        x='log10_p',
        y='name',
        size='intersection_size',
        #sizes=(50, 350),
        color='firebrick',
        edgecolor='black',
        alpha=0.85
    )
    plt.ylabel('')
    plt.legend(title = 'number of genes')
    plt.title('GO:BP Enrichment (g:Profiler)', fontsize=12)
    plt.grid(axis='x', linestyle='--', alpha=0.3)
    plt.tight_layout()
    pdf.savefig(fig)
    plt.close()
    return pd.DataFrame(results)

# Usage
freq = pd.read_pickle('data/summarization_large_table_hgnc_quantile_fisher.pkl')
freq.loc[:,'gene_symbol'] = freq.index
freq.loc[freq.loc[:,'membrane_protein'] != 'Yes', 'membrane_protein'] = ''
freq.loc[freq.loc[:,'plasma_protein'] != 'Yes', 'plasma_protein'] = ''
freq.loc[:,'membrane_protein_combined'] = ''
freq.loc[ (freq.loc[:,'membrane_protein'] == 'Yes'),'membrane_protein_combined'] = 'Yes'
freq.loc[ (freq.loc[:,'plasma_protein'] == 'Yes'),'membrane_protein_combined'] = 'Yes'
freq = freq.drop(columns = ['memebrane_protein'])
freq = freq.loc[:, ~freq.columns.str.contains('del_')]
freq = freq.loc[:, ~freq.columns.str.contains('amp_p')]
de = pd.read_csv('data/DE_summary_by_gene_gdc.csv', index_col = 0)
freq = pd.concat([freq,de], axis = 1)
freq.to_csv('data/sum_gdc.csv')
#print(freq.loc[:,'avg_log2FoldChange'].mean(), freq.loc[:,'avg_log2FoldChange'].std(), freq.loc[:,'avg_log2FoldChange'].sem())
freq = freq.loc[:,['gene_symbol','ER+_amp_freq', 'HER2+_amp_freq', 'TNBC_amp_freq', 'ER+_amp_FDR', 'HER2+_amp_FDR', 'TNBC_amp_FDR', 'All_amp_freq', 'chromosome_name', 'start_position', 'end_position', 'band', 'chr', 'spearman_r', 'spearman_p', 'wilcoxon_stat', 'wilcoxon_fdr', 'plasma_protein', 'membrane_protein', 'membrane_protein_combined', 'CommonEss', 'avg_log2FoldChange', 'n_tissues_sig','mean','mean_quantile']]
freq = freq.rename(columns = {'plasma_protein':'plasma_membrane_protein'})
if False:
    for i in ['ER+','HER2+','TNBC','All']:
        print(i)
        results = identify_recurrent_amplicons(freq,i)
        print(results)

import matplotlib.backends.backend_pdf
import seaborn as sns
pdf = matplotlib.backends.backend_pdf.PdfPages('../results/Fig_1_BC_go_plot_fisher.pdf')
if True:
    molecular = ['All','ER+','HER2+','TNBC']
    thres_freq = 0.15
    thres_cor = 0.2
    thres_wilcox = 0.001
    freq.loc[:,'sel'] = 0
    for i in molecular:
        if i == 'All':
            print(i)
            sel = freq.loc[ (freq.loc[:,i+'_amp_freq'] > thres_freq),:]
            freq.loc[:,i+'_freq_prioritize'] = 0
            freq.loc[sel.index,i+'_freq_prioritize'] = 1
            print(freq.loc[:,i+'_freq_prioritize'].sum())
            #sel = freq.loc[ (freq.loc[:,i+'_amp_freq'] > thres_freq) & (freq.loc[:,'spearman_r'] > thres_cor),:]
            sel = freq.loc[ (freq.loc[:,i+'_amp_freq'] > thres_freq) & (freq.loc[:,'wilcoxon_stat'] > 0) &  (freq.loc[:,'wilcoxon_fdr'] < thres_wilcox)&(freq.loc[:,'mean_quantile']>=3),:]
            freq.loc[sel.index,'sel'] = 1
            freq.loc[:,i+'_exp_prioritize'] = 0
            freq.loc[sel.index,i+'_exp_prioritize'] = 1
            print( (freq.loc[:,i+'_exp_prioritize'] == 1).sum())
        else:
            print(i)
            sel = freq.loc[ (freq.loc[:,i+'_amp_freq'] > thres_freq) & (freq.loc[:,i+'_amp_FDR'] < 0.0001)&(freq.loc[:,i+'_amp_freq']>freq.loc[:,'All_amp_freq']) ,:]
            freq.loc[:,i+'_freq_prioritize'] = 0
            freq.loc[sel.index,i+'_freq_prioritize'] = 1
            print(freq.loc[:,i+'_freq_prioritize'].sum())
            sel = freq.loc[ (freq.loc[:,i+'_amp_freq'] > thres_freq) &(freq.loc[:,'wilcoxon_stat'] > 0) &  (freq.loc[:,'wilcoxon_fdr'] < thres_wilcox) & (freq.loc[:,i+'_amp_FDR'] < 0.0001)&(freq.loc[:,i+'_amp_freq']>freq.loc[:,'All_amp_freq'])&(freq.loc[:,'mean_quantile']>=3),:]
            freq.loc[sel.index,'sel'] = 1
            freq.loc[:,i+'_exp_prioritize'] = 0
            freq.loc[sel.index,i+'_exp_prioritize'] = 1
            print( (freq.loc[:,i+'_exp_prioritize'] == 1).sum())
    print(freq.loc[(freq.loc[:,freq.columns.str.contains('freq_prioritize')].sum(axis = 1) >= 1),:])
    for i in molecular:
        print(i)
        results = identify_recurrent_amplicons(freq,i)
        print(results)
        if i != 'All':
            recurrent_genes = freq.copy()
            if i == 'ER+':
                recurrent_genes = recurrent_genes[~((recurrent_genes.loc[:,'HER2+_exp_prioritize']==1)|(recurrent_genes.loc[:,'TNBC_exp_prioritize']==1))]
            if i == 'HER2+':
                recurrent_genes = recurrent_genes[~((recurrent_genes.loc[:,'ER+_exp_prioritize']==1)|(recurrent_genes.loc[:,'TNBC_exp_prioritize']==1))]
            if i == 'TNBC':
                recurrent_genes = recurrent_genes[~((recurrent_genes.loc[:,'HER2+_exp_prioritize']==1)|(recurrent_genes.loc[:,'ER+_exp_prioritize']==1))]
            recurrent_genes = recurrent_genes[recurrent_genes.loc[:,i+'_exp_prioritize'] == 1]
            print(recurrent_genes)
#'''

#Utilizing Gemini to do literature review on membrane protein information
'''
import pandas as pd
import requests
import time
from openai import OpenAI  # Gemini is OpenAI-compatible

# 1. Setup API Configuration
# Get your key at: https://aistudio.google.com/app/apikey
GEMINI_API_KEY = "YOUR_GEMINI_API_KEY"
client = OpenAI(
    api_key="AIzaSyDrwIwApSnCfMgBF1DdcSSW4uXoVpKKOlo",
    base_url="https://generativelanguage.googleapis.com/v1beta/openai/"
)

def query_gemini_for_gene(gene_symbol):
    """Queries Gemini to perform a literature-based screening for a gene."""
    prompt = f"""
    Search the published scientific literature and public protein data bases and gene annotations 
    to determine if the gene '{gene_symbol}' is a transmembrane protein localized to the 
    cell membrane or not. Additionally, determine if it has the ability for internalization 
    upon ligand binding. Provide a Yes/No for both and a brief supporting citation if possible.
    """
    prompt = f"""
    Search the published scientific literature and public protein data bases and gene annotations 
    to determine if the gene '{gene_symbol}' is a membrane protein localized to the 
    cell membrane or not. Additionally, determine if it has the ability for internalization 
    upon ligand binding. Provide a Yes/No for both and a brief supporting citation if possible.
    """

    try:
        response = client.chat.completions.create(
            model="gemini-3-flash-preview", # Use flash for high-volume screening
            messages=[{"role": "user", "content": prompt}]
        )
        return response.choices[0].message.content
    except Exception as e:
        return f"Error: {str(e)}"

def get_uniprot_data(gene_symbol):
    """Retrieves validated subcellular location from UniProt API."""
    url = f"https://rest.uniprot.org/uniprotkb/search?query=gene:{gene_symbol} AND reviewed:yes&format=json"
    try:
        res = requests.get(url)
        data = res.json()
        if data['results']:
            # Extract Subcellular Location comments
            comments = data['results'][0].get('comments', [])
            locations = [c for c in comments if c.get('commentType') == 'SUBCELLULAR_LOCATION']
            return str(locations)
        return "Not found in reviewed UniProt"
    except:
        return "API Error"

# 2. Execution Loop
# Load your list of 228 genes
gene_list = ["ERBB2", "MAL2", "SUSD4"] # Replace with your full list
tmp = pd.read_csv('../data/top_sel_gene.txt', sep = '\t', index_col = 0)
tmp = tmp.dropna( how = 'all')
print(tmp)

results = []

print(f"Starting review for {len(gene_list)} genes...")

for gene in tmp.index:
    print(f"Processing {gene}...")
    
    # Get biological evidence
    #uniprot_info = get_uniprot_data(gene)
    
    # Get LLM Literature Synthesis
    lit_review = query_gemini_for_gene(gene)
    
    results.append({
        "Gene": gene,
        #"UniProt_Evidence": uniprot_info,
        "LLM_Literature_Review": lit_review
    })
    
    # Rate limiting (adjust based on your API tier)
    time.sleep(1) 

# 3. Save Results
df = pd.DataFrame(results)
df.to_csv("data/Gene_Literature_Review_Results_membrane.txt",sep = '\t', index=False)
print("Review complete. Results saved to Gene_Literature_Review_Results.xlsx")
#'''


