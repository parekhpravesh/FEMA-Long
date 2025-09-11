#!/usr/bin/env python
# coding: utf-8

# In[1]:


# This script contains an updated version of QC (january 2023); developed for anthropometric phenotypes
# This version is an update to ver2 [https://github.com/eugenniee/moba_qc/blob/main/QC-MoBa-ver2.ipynb] 
# which only focuses on height, weight, and BMI phenotypes from birth to first year in children
# Date modified: 17th January 2025 (PP)
# Converted from Jupyter notebook to regular Python script:
# jupyter nbconvert --to script ../scripts_source/MoBa-QC-20250117.ipynb (PP, 25-Aug-2025)

# In[2]:


import pandas as pd
import numpy as np
import math
import pyreadstat
import os
from scipy.stats import norm


# In[3]:


# Set directories and file names
dirConsent    = '/ess/p697/data/durable/phenotypes/sv_infofiles/Old'
dirMBRN       = '/ess/p697/data/durable/phenotypes/mbrn/'
dirPhenotype  = '/ess/p697/data/durable/phenotypes/mobaQ/PDB2445_MoBa_V12/'
dirGenetics   = '/cluster/projects/p697/genotype/MoBaPsychGen_v1/'
dirOutput     = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa'

fname_consent = 'PDB2445_SV_INFO_V12_20241101.sav'
fname_mbrn    = 'PDB2445_MBRN_541_v12.sav'
fname_q4      = 'PDB2445_Q4_6months_v12.sav'
fname_q5      = 'PDB2445_Q5_18months_v12.sav'
fname_famFile = 'MoBaPsychGen_v1-ec-eur-batch-basic-qc.fam'
fname_covFile = 'MoBaPsychGen_v1-ec-eur-batch-basic-qc-cov.txt'


# In[4]:


# Read consent information
df_consent, meta = pyreadstat.read_sav(os.path.join(dirConsent, fname_consent))
df_consent[['PREG_ID_2445']] = df_consent[['PREG_ID_2445']].astype('Int64')


# In[5]:


# Read registry data (MBRN) and variables of interest from questionnaires 
# Convert PREG_ID_2445 and BARN_NR to Int64 (getting rid of decimals)
# Creating an ID column to merge later

# MBRN
df_mbrn, meta = pyreadstat.read_sav(os.path.join(dirMBRN, fname_mbrn))
df_mbrn[['PREG_ID_2445', 'BARN_NR', 'KJONN']] = df_mbrn[['PREG_ID_2445', 'BARN_NR', 'KJONN']].astype('Int64')
df_mbrn['ID'] = [f'{preg_id}_{barn_nr}' for preg_id, barn_nr in zip(df_mbrn['PREG_ID_2445'].values, df_mbrn['BARN_NR'])]

# Questionnaire at 6 months
usecols_q4 = 'PREG_ID_2445 BARN_NR DD12 DD13 DD14 DD212 DD213 ALDER6UK_SJEKK DD218 DD219 ALDER3MND_SJEKK DD224 DD225 ALDER6MND_SJEKK'.split()
df_q4, meta = pyreadstat.read_sav(os.path.join(dirPhenotype, fname_q4), usecols=usecols_q4)
df_q4[['PREG_ID_2445', 'BARN_NR', 'DD12']] = df_q4[['PREG_ID_2445', 'BARN_NR', 'DD12']].astype('Int64')
df_q4['ID'] = [f'{preg_id}_{barn_nr}' for preg_id, barn_nr in zip(df_q4['PREG_ID_2445'].values, df_q4['BARN_NR'])]

# Questionnaire at 18 months
usecols_q5 = 'PREG_ID_2445 BARN_NR EE386 EE387 EE392 EE393 Q5_AGE_8_M Q5_AGE_1_Y'.split()
df_q5, meta = pyreadstat.read_sav(os.path.join(dirPhenotype, fname_q5), usecols=usecols_q5)
df_q5[['PREG_ID_2445', 'BARN_NR']] = df_q5[['PREG_ID_2445', 'BARN_NR']].astype('Int64')
df_q5['ID'] = [f'{preg_id}_{barn_nr}' for preg_id, barn_nr in zip(df_q5['PREG_ID_2445'].values, df_q5['BARN_NR'])]


# In[6]:


# Merge all dataframes
cols_mbrn = 'PREG_ID_2445 BARN_NR ID VEKT LENGDE SVLEN_DG KJONN FLERFODSEL MISD KROMOSOMFEIL DOWNS FAAR'.split()
cols_q4   = 'ID DD12 DD13 DD14 DD212 DD213 ALDER6UK_SJEKK DD218 DD219 ALDER3MND_SJEKK DD224 DD225 ALDER6MND_SJEKK'.split()
cols_q5   = 'ID EE386 EE387 EE392 EE393 Q5_AGE_8_M Q5_AGE_1_Y'.split()

df_child = pd.merge(df_mbrn[cols_mbrn], df_q4[cols_q4], on='ID', how='left')
df_child = pd.merge(df_child, df_q5[cols_q5], on='ID', how='left')

# Create a zero timepoint for age '0w_age'
df_child['0w_age'] = 0


# In[7]:


# Renaming columns for simplicity
df_child.rename(
    columns={
        'DD12':  'KJONN_Q4',  'DD13': '0w_weight_mb', 'DD212': '6w_weight', 'DD218': '3m_weight', 'DD224': '6m_weight',
        'EE386': '8m_weight', 'EE392': '12m_weight',  'FAAR':  'birth_yr'
    }, inplace=True
)

df_child.rename(
    columns={
        'DD14': '0w_height_mb', 'DD213': '6w_height', 'DD219': '3m_height', 'DD225': '6m_height',
        'EE387': '8m_height', 'EE393': '12m_height'
    }, inplace=True
)

df_child.rename(
    columns={
        'ALDER6UK_SJEKK': '6w_age', 'ALDER3MND_SJEKK': '3m_age', 'ALDER6MND_SJEKK': '6m_age', 'Q5_AGE_8_M': '8m_age',
        'Q5_AGE_1_Y': '12m_age', 'Q5_AGE_15_18_M': '15-18m_age', 'Q6_AGE_18_M': '18m_age', 'Q6_AGE_2_Y': '2y_age',
        'Q6_AGE_3_Y': '3y_age', 'AGE_MTHS_Q5AAR': '5y_age', 'AGE_MTHS_Q7': '7y_age', 'AGE_MTHS_Q8AAR': '8y_age'
    }, inplace=True
)


# In[8]:


# Ensure consent
df_child = pd.merge(df_consent, df_child, on='PREG_ID_2445', how='inner')


# In[9]:


# Part I. General QC
# Duplicated rows, critical missing values (birth_yr, sex, birth weight/height), timepoints, measurement units, classification of gestational length, zero APGAR scores, placenta weight


# In[10]:


# Checking that all participants have birth year; checking for duplicated rows
print(df_child['birth_yr'].isnull().sum(), df_child.duplicated().sum())


# In[11]:


# Excluding individuals with unknown sex both in MBRN and MoBa
# No individuals "unknown sex in MBRN + known sex in MoBa", checked: df_child[(df_child['KJONN'].isnull() & df_child['KJONN_mb'].notnull())][['ID']]
df_child['KJONN']    = df_child['KJONN'].where(df_child['KJONN'].between(1, 2))    # Treat everything except 1 and 2 as NaN
df_child['KJONN_Q4'] = df_child['KJONN_Q4'].where(df_child['KJONN_Q4'].between(1, 2))

idx = df_child['KJONN'].notnull()
df_child = df_child[idx].copy()
df_child.reset_index(drop=True, inplace=True)
print('exclude {} individuals (unknown sex), {} individuals remain'.format((~idx).sum(), len(df_child)))


# In[12]:


# There are discrepancies between MBRN and Q4 sex - not handling this
# There is also NA in KJONN_Q4
idx = df_child['KJONN'] != df_child['KJONN_Q4']
cols = 'KJONN KJONN_Q4'.split()
df_child.loc[idx, cols]


# In[13]:


# Add a column 'TERM' which characterizes gestational length
df_child['TERM'] = np.nan
df_child.loc[(df_child['SVLEN_DG'] <= 308) & (df_child['SVLEN_DG'] >= 294), 'TERM'] = 1  # pregnancies >= 42 weeks, <= 44 weeks: overdue
df_child.loc[(df_child['SVLEN_DG'] <  294) & (df_child['SVLEN_DG'] >= 259), 'TERM'] = 2  # pregnancies >= 37 weeks, < 42 weeks: full term
df_child.loc[(df_child['SVLEN_DG'] <  259) & (df_child['SVLEN_DG'] >= 224), 'TERM'] = 3  # pregnancies >= 32 weeks, < 37 weeks: moderately pretem
df_child.loc[(df_child['SVLEN_DG'] <  224) & (df_child['SVLEN_DG'] >= 196), 'TERM'] = 4  # pregnancies >= 28 weeks, < 32 weeks: very pretem
df_child.loc[(df_child['SVLEN_DG'] <  196) & (df_child['SVLEN_DG'] >= 154), 'TERM'] = 5  # pregnancies >= 22 weeks, < 28 weeks: extremely pretem


# In[14]:


# Excluding participants with unviable pregnancies (< 22 weeks) and biologically implausible values (gestation > 44 weeks)
idx = df_child['TERM'].between(1,5)
df_child = df_child[idx].copy()
df_child.reset_index(drop=True, inplace=True)
print('exclude {} individuals (pregnancy duration < 22 or > 44 weeks), {} individuals remain'.format((~idx).sum(), len(df_child)))


# In[15]:


# Excluding preterm births. Maybe not optimal for twins?
idx = df_child['TERM'].isin([1,2])
df_child = df_child[idx].copy()
df_child.reset_index(drop=True, inplace=True)
print('exclude {} individuals (gestational length < 37 weeks), {} individuals remain'.format((~idx).sum(), len(df_child)))


# In[16]:


# Excluding children with congenital malformities
idx_misd = df_child['MISD'].notnull()
idx = ~idx_misd
df_child = df_child[idx].copy()
df_child.reset_index(drop=True, inplace=True)
print('exclude {} individuals (congenitals malformities), {} individuals remain'.format((~idx).sum(), len(df_child)))


# In[17]:


# Excluding children with chromosomal abnormality
idx_chromo = df_child['KROMOSOMFEIL'].notnull()
idx = ~idx_chromo
df_child = df_child[idx].copy()
df_child.reset_index(drop=True, inplace=True)
print('exclude {} individuals (chromosomal abnormality), {} individuals remain'.format((~idx).sum(), len(df_child)))


# In[18]:


# Excluding children with Down's syndrome
idx_Downs = df_child['DOWNS'].notnull()
idx = ~idx_Downs
df_child = df_child[idx].copy()
df_child.reset_index(drop=True, inplace=True)
print('exclude {} individuals (Downs syndrome), {} individuals remain'.format((~idx).sum(), len(df_child)))


# In[19]:


# Replace timepoint outliers (for age 0-12m) with NaN. 
# Ex: if 3m_age > mode(6m_age) or 3m_age < mode(6w_age), treat 3m_age value as an outlier.
# This approach gives a high number of outliers, e. x. around 1200 for 6w, 1100 for 3m and 6 m (each), 2400 for 8m, 900 for 12m. Consider analyzing age curves?..
# This does not QC 12m itself since there is no subsequent time point included
timepoints = '0w 6w 3m 6m 8m 12m'.split()

df_child_old = df_child.copy()

for a, b, c in zip(timepoints[:-1], timepoints[1:], timepoints[2:]):
    mode_c = df_child_old[f'{c}_age'].mode()[0]
    mode_a = df_child_old[f'{a}_age'].mode()[0]
    print(mode_a, mode_c)
    
    idx = (df_child[f'{b}_age'] > mode_c) | (df_child[f'{b}_age'] < mode_a)
    print(f'{b}_age', 'num outliers: {}'.format(idx.sum()))
    df_child.loc[idx, f'{b}_age'] = np.nan


# In[20]:


# For 12m timepoint, ensure that the minimum age is greater than the mode for 8 months and less than 425 days
mode_8m = df_child_old['8m_age'].mode()[0]
idx = (df_child['12m_age'] < mode_8m) | (df_child['12m_age'] > 425)
print('12m_age', 'num outliers: {}'.format(idx.sum()))
df_child.loc[idx, '12m_age'] = np.nan


# In[21]:


# How many children do not have information about birth weight and/or legth in MBRN, but have this info in MoBa
# list = df_child[(df_child['VEKT'].isnull() & df_child['0w_weight_mb'].notnull()) | (df_child['LENGDE'].isnull()& df_child['0w_height_mb'].notnull())]['ID'].values.tolist()
# len(list)

# If MBRN data about birth weight and/or length are missing, they're replaced with MoBa data
df_child['VEKT'].fillna(df_child['0w_weight_mb'],   inplace = True)
df_child['LENGDE'].fillna(df_child['0w_height_mb'], inplace = True)

# Excluding individuals with unknown birth weight or length 
list = df_child[df_child['VEKT'].notnull() & df_child['LENGDE'].notnull()]['ID'].values.tolist()

idx = df_child['ID'].isin(list)
sum = len(df_child) - len(list)

df_child = df_child[idx].copy()
df_child.reset_index(drop=True, inplace=True)

print('exclude {} individuals (unknown birth weight or length), {} individuals remain'.format(sum, len(df_child)))


# In[22]:


# Rename variables from MBRN; remove MoBa variables for 0w_weight/height 
df_child = df_child.rename(columns={'VEKT': '0w_weight', 'LENGDE': '0w_height'}).copy()
df_child.drop(columns=['0w_weight_mb', '0w_height_mb'], inplace=True)


# In[23]:


# Replace 6w_age < 7 with NaN if weight gain is more than 400 g
idx = (df_child['6w_age'] < 7) & ((df_child['6w_weight'].values - df_child['0w_weight'].values) > 400)
df_outliers = df_child[idx][['PREG_ID_2445', '0w_weight', '6w_age', '6w_weight']]
df_child.loc[idx, '6w_age'] = np.nan
print(f'removing {len(df_outliers)} observations where 6w age < 7 and weight gain is >400g')
df_outliers  # what's removed


# In[24]:


# Part II. QC of anthropometric measurements (weight, height, BMI)


# In[25]:


# No longer used
# Birth length should not be less than 40 cms or greater than 60 (Bergen growth chart seems to have min around 45 and max around 56)
# Birth weight should not be less than 2000 grams or greater than 5500 (Bergen growth chart seems to have min around 2500 and max a bit below 5000)
# Eliminate values beyond these ranges
# df_child['0w_height'] = df_child['0w_height'].where(df_child['0w_height'].between(40, 60))
# df_child['0w_weight'] = df_child['0w_weight'].where(df_child['0w_weight'].between(2000, 5500))


# In[26]:


# For every age band, report the 99.5 and 0.5 percentile values - separately for males and females and combined
print('Height: \t 0.5Per (M) \t 99.5Per (M) \t 0.5Per (F) \t 99.5Per (F) \t 0.5Per (All) \t 99.5Per (All)')
timepoints = '0w 6w 3m 6m 8m 12m'.split()
for t in timepoints:
    per995_m = df_child[df_child['KJONN']==1][f'{t}_height'].quantile(0.995, interpolation = 'nearest')
    per005_m = df_child[df_child['KJONN']==1][f'{t}_height'].quantile(0.005, interpolation = 'nearest')
    
    per995_f = df_child[df_child['KJONN']==2][f'{t}_height'].quantile(0.995, interpolation = 'nearest')
    per005_f = df_child[df_child['KJONN']==2][f'{t}_height'].quantile(0.005, interpolation = 'nearest')

    per995_a = df_child[df_child['KJONN']==1][f'{t}_height'].quantile(0.995, interpolation = 'nearest')
    per005_a = df_child[df_child['KJONN']==1][f'{t}_height'].quantile(0.005, interpolation = 'nearest')
    print(t, '\t', per005_m, '\t', per995_m, '\t', per005_f, '\t', per995_f, '\t', per005_a, '\t', per995_a)

print('Weight: \t 0.5Per (M) \t 99.5Per (M) \t 0.5Per (F) \t 99.5Per (F) \t 0.5Per (All) \t 99.5Per (All)')
timepoints = '0w 6w 3m 6m 8m 12m'.split()
for t in timepoints:
    per995_m = df_child[df_child['KJONN']==1][f'{t}_weight'].quantile(0.995, interpolation = 'nearest')
    per005_m = df_child[df_child['KJONN']==1][f'{t}_weight'].quantile(0.005, interpolation = 'nearest')
    
    per995_f = df_child[df_child['KJONN']==2][f'{t}_weight'].quantile(0.995, interpolation = 'nearest')
    per005_f = df_child[df_child['KJONN']==2][f'{t}_weight'].quantile(0.005, interpolation = 'nearest')

    per995_a = df_child[df_child['KJONN']==1][f'{t}_weight'].quantile(0.995, interpolation = 'nearest')
    per005_a = df_child[df_child['KJONN']==1][f'{t}_weight'].quantile(0.005, interpolation = 'nearest')
    print(t, '\t', per005_m, '\t', per995_m, '\t', per005_f, '\t', per995_f, '\t', per005_a, '\t', per995_a)    


# In[27]:


# Split data frames into males and females
df_child_male   = df_child[df_child['KJONN']==1]
df_child_female = df_child[df_child['KJONN']==2]


# In[28]:


# Replace extreme height outliers with NaN using sex-specific 0.5 and 99.5 percentile values
timepoints = '0w 6w 3m 6m 8m 12m'.split()
for t in timepoints:
    per995_m = df_child_male[f'{t}_height'].quantile(0.995, interpolation = 'nearest')
    per005_m = df_child_male[f'{t}_height'].quantile(0.005, interpolation = 'nearest')

    per995_f = df_child_female[f'{t}_height'].quantile(0.995, interpolation = 'nearest')
    per005_f = df_child_female[f'{t}_height'].quantile(0.005, interpolation = 'nearest')

    # Indices with outlier values
    idx_m = (df_child_male[f'{t}_height']   > per995_m) | (df_child_male[f'{t}_height']   < per005_m)
    idx_f = (df_child_female[f'{t}_height'] > per995_f) | (df_child_female[f'{t}_height'] < per005_f)

    # Update user
    print(f'{t}_height', 'num outliers (males):   {} of {} observations'.format(idx_m.sum(), len(idx_m)))
    print(f'{t}_height', 'num outliers (females): {} of {} observations'.format(idx_f.sum(), len(idx_f)))

    # Replace with NaN
    df_child_male.loc[idx_m,   f'{t}_height'] = np.nan
    df_child_female.loc[idx_f, f'{t}_height'] = np.nan


# In[29]:


# Replace extreme weight outliers with NaN using sex-specific 0.5 and 99.5 percentile values
timepoints = '0w 6w 3m 6m 8m 12m'.split()
for t in timepoints:
    per995_m = df_child_male[f'{t}_weight'].quantile(0.995, interpolation = 'nearest')
    per005_m = df_child_male[f'{t}_weight'].quantile(0.005, interpolation = 'nearest')

    per995_f = df_child_female[f'{t}_weight'].quantile(0.995, interpolation = 'nearest')
    per005_f = df_child_female[f'{t}_weight'].quantile(0.005, interpolation = 'nearest')

    # Indices with outlier values
    idx_m = (df_child_male[f'{t}_weight']   > per995_m) | (df_child_male[f'{t}_weight']   < per005_m)
    idx_f = (df_child_female[f'{t}_weight'] > per995_f) | (df_child_female[f'{t}_weight'] < per005_f)

    # Update user
    print(f'{t}_weight', 'num outliers (males):   {} of {} observations'.format(idx_m.sum(), len(idx_m)))
    print(f'{t}_weight', 'num outliers (females): {} of {} observations'.format(idx_f.sum(), len(idx_f)))

    # Replace with NaN
    df_child_male.loc[idx_m,   f'{t}_weight'] = np.nan
    df_child_female.loc[idx_f, f'{t}_weight'] = np.nan


# In[30]:


# Re-merge male and female dataset
df_child = pd.concat([df_child_male, df_child_female])


# In[31]:


# Inspecting growth curves. Could be run iteratively until no data point is changed (but currently only once)
for a, b in zip(timepoints[:-1], timepoints[1:]):
    df_child[f'temp_w{b}/{a}'] = np.log2(np.divide(df_child[f'{b}_weight'].values, df_child[f'{a}_weight'].values))
    
    m = df_child[f'temp_w{b}/{a}'].median()
    u = df_child[f'temp_w{b}/{a}'].quantile(norm.cdf(3))
    l = df_child[f'temp_w{b}/{a}'].quantile(norm.cdf(-3))
    print(f'w_{b}/{a}', l, m, u)
    
    l_idx = (df_child[f'temp_w{b}/{a}'] < m)
    u_idx = ~l_idx
    
    df_child.loc[l_idx, f'temp_w{b}/{a}'] = (df_child.loc[l_idx, f'temp_w{b}/{a}'] - m) / (m - l)
    df_child.loc[u_idx, f'temp_w{b}/{a}'] = (df_child.loc[u_idx, f'temp_w{b}/{a}'] - m) / (u - m)


# In[32]:


# Checking 6w timepoint manually
cols = ['PREG_ID_2445', '0w_weight', '6w_weight', '3m_weight', '6m_weight', '8m_weight', '12m_weight', 'temp_w6w/0w', 'temp_w3m/6w', 'temp_w6m/3m', 'temp_w8m/6m', 'temp_w12m/8m']
idx = ((df_child['temp_w6w/0w'] > 1) & (df_child['temp_w3m/6w'] < -1) | (df_child['temp_w6w/0w'] < -1) & (df_child['temp_w3m/6w'] > 1))
df_child.loc[idx, cols]


# In[33]:


# Inspecting growth curves. Could be run iteratively until no data point is changed; currently only once
for a, b, c in zip(timepoints[:-1], timepoints[1:], timepoints[2:]):
    idx = ((df_child[f'temp_w{b}/{a}'] > 1) & (df_child[f'temp_w{c}/{b}'] < -1) | (df_child[f'temp_w{b}/{a}'] < -1) & (df_child[f'temp_w{c}/{b}'] > 1))
    df_child.loc[idx, f'{b}_weight'] = np.nan
    print(a,b,c,np.sum(idx))


# In[34]:


for a, b in zip(timepoints[:-1], timepoints[1:]):
    df_child[f'temp_h{b}/{a}'] = np.log2(np.divide(df_child[f'{b}_height'].values, df_child[f'{a}_height'].values))
    
    m = df_child[f'temp_h{b}/{a}'].median()
    u = df_child[f'temp_h{b}/{a}'].quantile(norm.cdf(3))    
    l = df_child[f'temp_h{b}/{a}'].quantile(norm.cdf(-3))
    print(f'h{b}/{a}', l, m, u)
    
    l_idx = (df_child[f'temp_h{b}/{a}'] < m)
    u_idx = ~l_idx
    
    df_child.loc[l_idx, f'temp_h{b}/{a}'] = (df_child.loc[l_idx, f'temp_h{b}/{a}'] - m) / (m - l)
    df_child.loc[u_idx, f'temp_h{b}/{a}'] = (df_child.loc[u_idx, f'temp_h{b}/{a}'] - m) / (u - m)


# In[35]:


for a, b, c in zip(timepoints[:-1], timepoints[1:], timepoints[2:]):
    idx = ((df_child[f'temp_h{b}/{a}'] > 1) & (df_child[f'temp_h{c}/{b}'] < -1) | (df_child[f'temp_h{b}/{a}'] < -1) & (df_child[f'temp_h{c}/{b}'] > 1))
    df_child.loc[idx, f'{b}_height'] = np.nan
    print(a,b,c,np.sum(idx))


# In[36]:


# Drop temporary columms
temp_cols = [col for col in df_child.columns if 'temp' in col]
print(temp_cols)
df_child.drop(columns=temp_cols, inplace=True)

# Calculating BMI
bmi    = ['0w_bmi', '6w_bmi', '3m_bmi', '6m_bmi', '8m_bmi', '12m_bmi']
weight = ['0w_weight', '6w_weight', '3m_weight', '6m_weight', '8m_weight', '12m_weight']
height = ['0w_height', '6w_height', '3m_height', '6m_height', '8m_height', '12m_height']

for b,w,h in zip(bmi, weight, height):
        df_child[b] = 10 * np.divide(df_child[w].values, np.multiply(df_child[h].values, df_child[h].values))
        
df_child[bmi]


# In[37]:


df_child.head()


# In[38]:


# Part III. Creating a subset for FEMA analysis; merging with genotyping covariates
df_work = df_child.copy()


# In[39]:


# Read info on subjects who have been genotyped
df_fam = pd.read_csv(os.path.join(dirGenetics, fname_famFile), delimiter=' ', 
                     header=None, names='FID IID Father_SENTRIXID Mother_SENTRIXID sex pheno'.split())

# Ensure sex is integer
df_fam[['sex']] = df_fam[['sex']].astype('Int64')

# Read genetics covariates file
cov = pd.read_csv(os.path.join(dirGenetics, fname_covFile), sep='\t')

# Subset to only keep children
cov = cov[cov['Role']=='Child']

# Merge cov with df_fam
cov = pd.merge(cov, df_fam, left_on='IID', right_on='IID', how='inner')

# Merge df_work with genetic covariates
df_work = pd.merge(df_work, cov, left_on='ID', right_on='ID_2445', how='inner')

# Rename FID_x as FID
df_work.rename(columns={'FID_x':'FID'}, inplace=True)


# In[40]:


# Check for discrepancies between genotyped sex and annotated sex
tmp = df_work.loc[df_work['KJONN'] != df_work['SEX'], 'PREG_ID_2445']
idx = df_work['PREG_ID_2445'].isin(tmp)
df_work = df_work[~idx]

# df_work.loc[idx, ['PREG_ID_2445', 'KJONN', 'KJONN_Q4','SEX']]
# idx = (df_work['KJONN_Q4'] != df_work['SEX'])
# display(df_work.loc[idx, ['PREG_ID_2445', 'KJONN', 'KJONN_Q4','SEX']])

# idx = df_work['SEX']==0
# display(df_work.loc[idx])
# Remove 3 subjects from analysis
# df_test_merged.drop(labels=[936,17455,64644], axis=0, inplace=True)


# In[41]:


# Temporary dataframes for weight, height, bmi; long format
df_tmp_weight = pd.melt(df_work, id_vars =['ID_2445'] , 
                 value_vars = weight).rename(columns={'variable':'timepoint', 'value':'weight'})
df_tmp_weight['timepoint'] = [x.split('_')[0] for x in df_tmp_weight['timepoint'].values]

df_tmp_length = pd.melt(df_work, id_vars =['ID_2445'], value_vars = height).rename(columns={'variable':'timepoint', 'value':'height'})
df_tmp_length['timepoint'] = [x.split('_')[0] for x in df_tmp_length['timepoint'].values]

age = ['0w_age', '6w_age', '3m_age', '6m_age', '8m_age', '12m_age']

df_tmp_age = pd.melt(df_work, id_vars =['ID_2445'], value_vars = age).rename(columns={'variable':'timepoint', 'value':'age'})
df_tmp_age['timepoint'] = [x.split('_')[0] for x in df_tmp_age['timepoint'].values]

df_tmp_bmi = pd.melt(df_work, id_vars =['ID_2445'], value_vars = bmi).rename(columns={'variable':'timepoint', 'value':'bmi'})
df_tmp_bmi['timepoint'] = [x.split('_')[0] for x in df_tmp_bmi['timepoint'].values]


# In[42]:


df_tmp1 = pd.merge(df_tmp_weight, df_tmp_length, on = ['ID_2445', 'timepoint'], how = 'left')
df_tmp2 = pd.merge(df_tmp1, df_tmp_age, on = ['ID_2445', 'timepoint'], how = 'left')
df_tmp3 = pd.merge(df_tmp2, df_tmp_bmi, on = ['ID_2445', 'timepoint'], how = 'left')
df_tmp3['Role'] = 'Child'

print(len(df_tmp_weight), len(df_tmp_length), len(df_tmp_age), len(df_tmp_bmi), len(df_tmp3))
print(f'duplicated ID, timepoint pairs: {np.sum(df_tmp3[["ID_2445", "timepoint"]].duplicated(keep=False))}')


# In[43]:


# Rename some columns for simplicity
df_work.rename(columns={'PREG_ID_2445': 'preg_id', 'M_ID_2445': 'm_id', 'F_ID_2445': 'f_id'}, inplace=True)


# In[44]:


# Just in case; to confirm that ID's are equal
#df_test_merged['ID_2445'].equals(df_test_merged['ID']) 
cols = ['ID', 'preg_id', 'BARN_NR', 'Role', 'birth_yr', 'm_id', 'f_id', 'FID', 'IID', 'SENTRIXID', 'Father_SENTRIXID', 'Mother_SENTRIXID', 
        'KJONN', 'genotyping_batch', 'imputation_batch'] + \
    [f'PC{i}' for i in range(1, 21)] 

df_work[cols].to_csv(f'{dirOutput}/subjects_2025_01_21.csv', index=False, sep='\t')
df_tmp3.to_csv(f'{dirOutput}/observations_2025_01_21.csv', index=False, sep='\t')

