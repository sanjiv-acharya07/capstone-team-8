import pandas as pd

df = pd.read_excel("Mito_Results_All_Drugs_Consolidated.xlsx", sheet_name='All_States')

dox = df['Drug']=='DOX'
df_dox = df[dox]

epi = df['Drug'] =='EPI'
df_epi = df[epi]

dau = df['Drug']=='DAU'
df_dau = df[dau]

ida = df['Drug']=='IDA'
df_ida = df[ida]

metrics = ['Cam', 'ADPm', 'Dpsi', 'NADHm', 'Hm', 'Pim', 'ISO', 'aKG', 'SCoA', 'Succ', 'FUM', 'MAL', 'Oaa', 'NADPHm', 'SO2m', 'SO2i', 'H2O2m', 'H2O2i', 'GSHm', 
'GSHi', 'GSSGm', 'TrxSH2m', 'TrxSH2i', 'PSSGm', 'PSSGi', 'Q_n', 'Qdot_n', 'QH2_n', 'QH2_p', 'Qdot_p', 'Q_p', 'b1', 'b2', 'b3', 'FeS_ox', 'c1_ox', 'c_ox', 'mtDNA']

from scipy.stats import ttest_rel

for metric in metrics:
    pivot_dau = df_dau.pivot_table(index='Day', columns='Condition', values=metric)
    with open("Dau tests.txt", "a") as f:
        print("DAU:" + metric, file=f)
        if ttest_rel(pivot_dau['DMSO'], pivot_dau['Toxic']).pvalue < 0.05:
            print("DMSO vs Toxic:", ttest_rel(pivot_dau['DMSO'], pivot_dau['Toxic']).pvalue, file=f)
        if ttest_rel(pivot_dau['DMSO'], pivot_dau['Therapeutic']).pvalue < 0.05:
            print("DMSO vs Therapeutic:", ttest_rel(pivot_dau['DMSO'], pivot_dau['Therapeutic']).pvalue, file=f)
        if ttest_rel(pivot_dau['Toxic'], pivot_dau['Therapeutic']).pvalue < 0.05:
            print("Toxic vs Therapeutic:", ttest_rel(pivot_dau['Toxic'], pivot_dau['Therapeutic']).pvalue, file=f)


for metric1 in metrics:
    pivot_ida = df_ida.pivot_table(index='Day', columns='Condition', values=metric1)
    with open('IDA tests.txt', 'a') as e:
        print("IDA:" + metric1, file=e)
        if ttest_rel(pivot_ida['DMSO'], pivot_ida['Toxic']).pvalue < 0.05:

            print("DMSO vs Toxic:", ttest_rel(pivot_ida['DMSO'], pivot_ida['Toxic']).pvalue, file=e)
        if ttest_rel(pivot_ida['DMSO'], pivot_ida['Therapeutic']).pvalue < 0.05:

            print("DMSO vs Therapeutic:", ttest_rel(pivot_ida['DMSO'], pivot_ida['Therapeutic']).pvalue, file=e)
        if ttest_rel(pivot_ida['Toxic'], pivot_ida['Therapeutic']).pvalue < 0.05:
            print("Toxic vs Therapeutic:", ttest_rel(pivot_ida['Toxic'], pivot_ida['Therapeutic']).pvalue, file=e)
