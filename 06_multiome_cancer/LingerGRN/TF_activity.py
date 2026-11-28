
def quantile_normalize(df):
    rank_mean = df.stack().groupby(df.rank(method='first').stack().astype(int)).mean()
    return df.rank(method='min').stack().astype(int).map(rank_mean).unstack()
def bulk_reg(outdir,GRNdir,genome,chrN):    
    from LingerGRN.LL_net import load_region
    from LingerGRN.LL_net import load_TFbinding
    from LingerGRN.LL_net import load_TF_RE
    from LingerGRN.LL_net import load_RE_TG
    from LingerGRN.LL_net import load_RE_TG_distance
    from scipy.sparse import coo_matrix
    #O_overlap, N_overlap,O_overlap_u,N_overlap_u,O_overlap_hg19_u=load_region(outdir,GRNdir,genome,chrN)
    O_overlap, N_overlap, O_overlap_u, N_overlap_u, O_overlap_hg19_u = load_region(GRNdir, genome, chrN, outdir)
    TFbinding=load_TFbinding(GRNdir,O_overlap,O_overlap_u,O_overlap_hg19_u,chrN)
    mat=load_TF_RE(GRNdir,chrN,O_overlap,O_overlap_u,O_overlap_hg19_u)
    TFoverlap = list(set(mat.columns) & set(TFbinding.columns))
    mat = mat[TFoverlap]
    TFbinding = TFbinding[TFoverlap]
    mat_m=np.mean(mat.values[mat>0])
    mat = mat / mat_m
    mat.values[mat.values<0]=0
    TFbinding = TFbinding / TFbinding.mean(axis=1).mean()
    S = np.log(mat+TFbinding+0.1)
    S.index=N_overlap
    S = S.groupby(S.index).max()
    sparse_S,TGset=load_RE_TG(GRNdir,chrN,O_overlap_u,O_overlap_hg19_u,O_overlap)
    sparse_S+=0.1
    sparse_dis=load_RE_TG_distance(GRNdir,chrN,O_overlap_hg19_u,O_overlap_u,O_overlap,TGset)
    Score=sparse_S.multiply(sparse_dis.values)
    Score=pd.DataFrame(Score.values,index=N_overlap,columns=TGset)
    Score=Score.groupby(Score.index).max()
    data = Score.values[Score.values!=0] 
    rows, cols = np.nonzero(Score.values) 
    coo = coo_matrix((data,(rows,cols)),shape=Score.shape)
    combined = np.zeros([len(data),3], dtype=object) 
    combined[:,0]=Score.index[coo.row]
    combined[:,1]=np.array(TGset)[coo.col]
    combined[:,2]=coo.data
    combined=pd.DataFrame(combined)
    return S,combined
def TF_RE2m(result_RE_TG,REset):
    from scipy.sparse import coo_matrix
    TGset=result_RE_TG['TG'].unique()
    #REset=result_RE_TG.['TG'].unique()
    col_dict = {col: i for i, col in enumerate(TGset)}
    row_dict = {row: i for i, row in enumerate(REset)}
# Map the column names and row names to integer indices in the DataFrame
    result_RE_TG["col_index"] = result_RE_TG["TG"].map(col_dict)
    result_RE_TG["row_index"] = result_RE_TG["RE"].map(row_dict)
    # Extract the column indices, row indices, and values from the DataFrame
    col_indices = result_RE_TG["col_index"].tolist()
    row_indices = result_RE_TG["row_index"].tolist()
    values = result_RE_TG["Score"].tolist()
    # Create the sparse matrix using coo_matrix
    sparse_S = coo_matrix((values, (row_indices, col_indices)),shape=(len(REset), len(TGset)))
    sparse_S.colnames = TGset
    sparse_S.rownames = REset
    cis=sparse_S.toarray()
    cis=pd.DataFrame(cis,index=REset,columns=TGset)
    return cis
import scipy.io as sio
import numpy as np
import pandas as pd
def regulon(outdir, adata_RNA, GRNdir, network, genome):
    import numpy as np
    import pandas as pd

    if network == 'cell population':
        trans_reg = pd.read_csv(outdir + 'cell_population_trans_regulatory.txt', sep='\t', index_col=0)

    elif network == 'general':
        from tqdm import tqdm
        chrom = ['chr' + str(i + 1) for i in range(22)]
        chrom.append('chrX')
        result_TF_RE = pd.DataFrame([])
        result_RE_TG = pd.DataFrame([])

        for i in tqdm(range(23)):
            chrN = chrom[i]
            TF_RE, RE_TG = bulk_reg(outdir, GRNdir, genome, chrN)
            RE_TG.columns = ['RE', 'TG', 'Score']
            result_RE_TG = pd.concat([result_RE_TG, RE_TG], axis=0, join='outer')
            result_TF_RE = pd.concat([result_TF_RE, TF_RE], axis=0, join='outer')

        TFset = result_TF_RE.columns
        REset = result_TF_RE.index
        cis = TF_RE2m(result_RE_TG, REset)
        TGset = cis.columns

        from LingerGRN.LL_net import load_TF_TG
        TF_TG = load_TF_TG(GRNdir, TFset, TGset)

        trans_reg = np.matmul(result_TF_RE.values.T, cis.values).T * (TF_TG.values)
        trans_reg = pd.DataFrame(trans_reg, index=TGset, columns=TFset)

    else:
        trans_reg = pd.read_csv(
            outdir + 'cell_type_specific_trans_regulatory_' + network + '.txt',
            sep='\t',
            index_col=0
        )

    # ---- memory-safe RNA loading ----
    gene_ids = pd.Index(adata_RNA.var['gene_ids'].astype(str))
    trans_genes = pd.Index(trans_reg.index.astype(str))
    gene_overlap = gene_ids.intersection(trans_genes)

    trans_reg = trans_reg.loc[gene_overlap]

    gene_mask = gene_ids.isin(gene_overlap)
    adata_sub = adata_RNA[:, gene_mask].copy()

    sub_gene_ids = pd.Index(adata_sub.var['gene_ids'].astype(str))
    order = sub_gene_ids.get_indexer(gene_overlap)
    adata_sub = adata_sub[:, order]

    RNA = pd.DataFrame(
        adata_sub.X.T.toarray(),
        index=gene_overlap,
        columns=adata_sub.obs['barcode'].values
    )

    row = trans_reg.sum(axis=1).values[:, np.newaxis] + trans_reg.sum(axis=1).mean() * 1e-6
    colsum = trans_reg.sum(axis=0).values[:, np.newaxis] + trans_reg.sum(axis=0).mean() * 1e-6
    data_norm = trans_reg.values / (row * colsum.T) * row.sum()
    E = (row * colsum.T) / row.sum()

    RNA = RNA / RNA.sum(axis=0)
    RNA_norm = quantile_normalize(RNA)

    regulon = (np.dot(trans_reg.values.T, RNA_norm.values) - np.dot(E.T, RNA_norm.values)) / np.dot(E.T, RNA_norm.values)
    regulon = pd.DataFrame(regulon, index=trans_reg.columns, columns=RNA_norm.columns)
    return regulon

import numpy as np
import pandas as pd
from scipy import sparse

def regulon_sparse(outdir, adata_RNA, GRNdir, network, genome, use_log1p=True, scale_factor=1e4):
    """
    Memory-safe regulon activity calculation.

    Returns
    -------
    regulon : pandas.DataFrame
        rows = TFs
        cols = cells
    """

    # ------------------------------------------------------------------
    # 1. Load trans-regulatory matrix
    # ------------------------------------------------------------------
    if network == 'cell population':
        trans_reg = pd.read_csv(
            outdir + 'cell_population_trans_regulatory.txt',
            sep='\t',
            index_col=0
        )

    elif network == 'general':
        from tqdm import tqdm
        chrom = ['chr' + str(i + 1) for i in range(22)] + ['chrX']
        result_TF_RE = pd.DataFrame([])
        result_RE_TG = pd.DataFrame([])

        for chrN in tqdm(chrom):
            TF_RE, RE_TG = bulk_reg(outdir, GRNdir, genome, chrN)
            RE_TG.columns = ['RE', 'TG', 'Score']
            result_RE_TG = pd.concat([result_RE_TG, RE_TG], axis=0, join='outer')
            result_TF_RE = pd.concat([result_TF_RE, TF_RE], axis=0, join='outer')

        TFset = result_TF_RE.columns
        REset = result_TF_RE.index
        cis = TF_RE2m(result_RE_TG, REset)
        TGset = cis.columns

        from LingerGRN.LL_net import load_TF_TG
        TF_TG = load_TF_TG(GRNdir, TFset, TGset)

        trans_reg = np.matmul(result_TF_RE.values.T, cis.values).T * TF_TG.values
        trans_reg = pd.DataFrame(trans_reg, index=TGset, columns=TFset)

    else:
        trans_reg = pd.read_csv(
            outdir + f'cell_type_specific_trans_regulatory_{network}.txt',
            sep='\t',
            index_col=0
        )

    # ------------------------------------------------------------------
    # 2. Match genes between trans_reg and AnnData
    # ------------------------------------------------------------------
    gene_ids = pd.Index(adata_RNA.var['gene_ids'].astype(str))
    trans_genes = pd.Index(trans_reg.index.astype(str))
    gene_overlap = trans_genes.intersection(gene_ids)

    if len(gene_overlap) == 0:
        raise ValueError("No overlapping genes between trans_reg and adata_RNA.var['gene_ids'].")

    trans_reg = trans_reg.loc[gene_overlap]

    # Get AnnData columns in exactly the same order as trans_reg.index
    gene_pos = pd.Series(np.arange(len(gene_ids)), index=gene_ids)
    col_idx = gene_pos.loc[gene_overlap].values
    adata_sub = adata_RNA[:, col_idx]

    # ------------------------------------------------------------------
    # 3. Sparse RNA normalization
    #    AnnData X is cells x genes
    # ------------------------------------------------------------------
    X = adata_sub.X
    if not sparse.issparse(X):
        X = sparse.csr_matrix(X)
    else:
        X = X.tocsr()

    # library-size normalization per cell
    libsize = np.asarray(X.sum(axis=1)).ravel()
    libsize[libsize == 0] = 1.0

    scale = scale_factor / libsize
    X_norm = X.multiply(scale[:, None])

    if use_log1p:
        X_norm = X_norm.copy()
        X_norm.data = np.log1p(X_norm.data)

    # transpose to genes x cells for multiplication
    RNA_gc = X_norm.T.tocsr()   # shape: genes x cells

    # ------------------------------------------------------------------
    # 4. Compute expected matrix E from trans_reg
    # ------------------------------------------------------------------
    W = trans_reg.values.astype(np.float64)   # genes x TFs

    row = W.sum(axis=1, keepdims=True)
    row = row + row.mean() * 1e-6

    colsum = W.sum(axis=0, keepdims=True).T
    colsum = colsum + colsum.mean() * 1e-6

    E = (row @ colsum.T) / row.sum()   # genes x TFs

    # ------------------------------------------------------------------
    # 5. Regulon score
    #    Want TF x cell output
    # ------------------------------------------------------------------
    # W.T @ RNA
    obs = W.T @ RNA_gc          # dense x sparse -> dense ndarray typically
    exp = E.T @ RNA_gc

    # convert exp if sparse-like
    if sparse.issparse(obs):
        obs = obs.toarray()
    if sparse.issparse(exp):
        exp = exp.toarray()

    denom = exp.copy()
    denom[denom == 0] = 1e-12

    reg = (obs - exp) / denom   # TF x cell

    regulon = pd.DataFrame(
        reg,
        index=trans_reg.columns.astype(str),
        columns=adata_sub.obs['barcode'].astype(str).values
    )
    return regulon

#def master_regulator(regulon_score,adata_RNA,celltype):
#    import pandas as pd
#    import statsmodels.stats.multitest as smm
#    from scipy import stats
#    #label=pd.read_csv(outdir+labels,sep='\t',header=None)
#    #label = label.astype(str)
#    #label.columns=['celltype']
#    label=pd.DataFrame(adata_RNA.obs['label'].values.tolist(),columns=['celltype'])
#    label = label.astype(str)
#    if celltype in label['celltype'].values:
## Assuming X and Y are DataFrames with multiple variables/columns
#        idx=regulon_score.columns[np.isin(label['celltype'],celltype)]
#        X=regulon_score[idx]
#        idx=regulon_score.columns[np.isin(label['celltype'],celltype)==0]
#        Y=regulon_score[idx]
## Initialize an empty DataFrame to store the t-test results
#        t_test_results = np.zeros((regulon_score.shape[0],2))
#    # Iterate over the columns/variables in X and Y
#        for i in range(X.shape[0]):
#            row= regulon_score.index[i]
#    # Perform the t-test between X and Y for the current variable
#            #t_stat, p_value = stats.ttest_ind(X.loc[row], Y.loc[row],alternative='greater')   
#            t_stat, p_value = stats.ttest_ind(X.loc[row], Y.loc[row], alternative='greater', equal_var=False)
#    # Append the results to the DataFrame
#            t_test_results[i,0] = t_stat 
#            t_test_results[i,1] = p_value
#        t_test_results[np.isnan(t_test_results)]=1
#        t_test_results=pd.DataFrame(t_test_results,index=regulon_score.index,columns=['t_stat','p_value'])
#        t_test_results['adj_p']= smm.multipletests(t_test_results['p_value'], method='fdr_bh')[1]
#    elif celltype=='all':
#        label_set=np.array(list(set(label['celltype'].values)))
#        t_test_results = np.zeros((regulon_score.shape[0],3*len(label_set)))
#        for j in range(len(label_set)):
#            idx=regulon_score.columns[np.isin(label['celltype'],label_set[j])]
#            X=regulon_score[idx]
#            idx=regulon_score.columns[np.isin(label['celltype'],label_set[j])==0]
#            Y=regulon_score[idx]
## Initialize an empty DataFrame to store the t-test results
#    # Iterate over the columns/variables in X and Y
#            for i in range(X.shape[0]):
#                row= regulon_score.index[i]
#    # Perform the t-test between X and Y for the current variable
#                #t_stat, p_value = stats.ttest_ind(X.loc[row], Y.loc[row],alternative='greater')   
#                t_stat, p_value = stats.ttest_ind(X.loc[row], Y.loc[row], alternative='greater', equal_var=False)
#    # Append the results to the DataFrame
#                p_value = np.nan_to_num(p_value, nan=1)
#                t_test_results[i,3*j+1] = p_value 
#                t_test_results[i,3*j] = t_stat
#            t_test_results[:,3*j+2]=smm.multipletests(t_test_results[:,3*j+1], method='fdr_bh')[1]
#        t_test_results=pd.DataFrame(t_test_results,index=regulon_score.index)
#        col=[0 for kk in range(len(label_set)*3)]
#        for j in range(len(label_set)):
#            col[3*j]=label_set[j]+'_t_stat'
#            col[3*j+1]=label_set[j]+'_p_value'
#            col[3*j+2]=label_set[j]+'_adj_p'
#        t_test_results.columns=col
#    return t_test_results
#def master_regulator(regulon_score, adata_RNA, celltype_1, celltype_2, var_eps=1e-12):
#    import numpy as np
#    import pandas as pd
#    import statsmodels.stats.multitest as smm
#    from scipy import stats
#
#    label = pd.DataFrame(adata_RNA.obs['label'].values.tolist(), columns=['celltype'])
#    label = label.astype(str)
#
#    celltype_1 = str(celltype_1)
#    celltype_2 = str(celltype_2)
#
#    if celltype_1 not in label['celltype'].values:
#        raise ValueError(f"{celltype_1} not found in adata_RNA.obs['label']")
#    if celltype_2 not in label['celltype'].values:
#        raise ValueError(f"{celltype_2} not found in adata_RNA.obs['label']")
#
#    idx1 = regulon_score.columns[np.isin(label['celltype'], celltype_1)]
#    idx2 = regulon_score.columns[np.isin(label['celltype'], celltype_2)]
#
#    X = regulon_score[idx1]
#    Y = regulon_score[idx2]
#
#    out = np.zeros((regulon_score.shape[0], 6), dtype=object)
#
#    for i in range(regulon_score.shape[0]):
#        tf = regulon_score.index[i]
#        x = np.asarray(X.loc[tf], dtype=float)
#        y = np.asarray(Y.loc[tf], dtype=float)
#
#        var_x = np.nanvar(x)
#        var_y = np.nanvar(y)
#        mean_x = np.nanmean(x)
#        mean_y = np.nanmean(y)
#
#        mean_diff = mean_x - mean_y
#
#        sd_pooled = np.sqrt((var_x + var_y) / 2)
#        if sd_pooled < var_eps:
#            cohens_d = 0.0
#        else:
#            cohens_d = mean_diff / sd_pooled
#
#        if (var_x < var_eps or var_y < var_eps):
#            t_stat = 0.0
#            p_value = 1.0
#            note = "at_least_one_group_nearly_constant"
#        else:
#            t_stat, p_value = stats.ttest_ind(
#                x, y,
#                alternative='two-sided',
#                equal_var=False,
#                nan_policy='omit'
#            )
#            t_stat = np.nan_to_num(t_stat, nan=0.0, posinf=0.0, neginf=0.0)
#            p_value = np.nan_to_num(p_value, nan=1.0, posinf=1.0, neginf=1.0)
#            note = ""
#
#        out[i, 0] = t_stat
#        out[i, 1] = p_value
#        out[i, 2] = mean_diff
#        out[i, 3] = cohens_d
#        out[i, 4] = sd_pooled
#        out[i, 5] = note
#
#    t_test_results = pd.DataFrame(
#        out,
#        index=regulon_score.index,
#        columns=['t_stat', 'p_value', 'mean_diff', 'cohens_d', 'sd_pooled', 'note']
#    )
#
#    t_test_results['t_stat'] = pd.to_numeric(t_test_results['t_stat'])
#    t_test_results['p_value'] = pd.to_numeric(t_test_results['p_value'])
#    t_test_results['mean_diff'] = pd.to_numeric(t_test_results['mean_diff'])
#    t_test_results['cohens_d'] = pd.to_numeric(t_test_results['cohens_d'])
#    t_test_results['sd_pooled'] = pd.to_numeric(t_test_results['sd_pooled'])
#
#    t_test_results['adj_p'] = smm.multipletests(t_test_results['p_value'], method='fdr_bh')[1]
#    t_test_results['celltype_1'] = celltype_1
#    t_test_results['celltype_2'] = celltype_2
#
#    return t_test_results
def bh_adjust_logp(log_p):
    import numpy as np

    log_p = np.asarray(log_p, dtype=float)
    m = len(log_p)

    order = np.argsort(log_p)  # most significant = most negative
    ranked_logp = log_p[order]

    ranks = np.arange(1, m + 1)

    # log(q_i) = log(p_i) + log(m / rank_i)
    log_q_ranked = ranked_logp + np.log(m / ranks)

    # BH monotonicity from largest p to smallest p
    log_q_ranked = np.minimum.accumulate(log_q_ranked[::-1])[::-1]

    # q cannot exceed 1, so log(q) <= 0
    log_q_ranked = np.minimum(log_q_ranked, 0.0)

    log_q = np.empty_like(log_q_ranked)
    log_q[order] = log_q_ranked

    return log_q

def welch_log_p_two_sided(t_stat, df, mp_dps=100):
    import numpy as np
    from scipy import stats
    import mpmath as mp

    t_abs = abs(float(t_stat))
    df = float(df)

    # First try scipy logsf
    log_p = np.log(2.0) + stats.t.logsf(t_abs, df)

    if np.isfinite(log_p):
        return float(log_p)

    # Arbitrary-precision fallback
    mp.mp.dps = mp_dps

    t_mp = mp.mpf(str(t_abs))
    df_mp = mp.mpf(str(df))

    x = df_mp / (df_mp + t_mp**2)
    a = df_mp / 2
    b = mp.mpf("0.5")

    # two-sided p-value for t distribution
    p = mp.betainc(a, b, 0, x, regularized=True)

    return float(mp.log(p))

def master_regulator(
    regulon_score,
    adata_RNA,
    celltype_1,
    celltype_2,
    var_eps=1e-12,
    use_hedges_g=False
):
    import numpy as np
    import pandas as pd
    import statsmodels.stats.multitest as smm
    from scipy import stats

    celltype_1 = str(celltype_1)
    celltype_2 = str(celltype_2)

    # ------------------------------------------------------------
    # 1. Build cell labels aligned to regulon_score columns
    # ------------------------------------------------------------
    if 'label' not in adata_RNA.obs.columns:
        raise ValueError("adata_RNA.obs['label'] not found")

    # Try to align by barcode first if possible; otherwise fall back to obs order
    if 'barcode' in adata_RNA.obs.columns:
        label_map = pd.Series(
            adata_RNA.obs['label'].astype(str).values,
            index=adata_RNA.obs['barcode'].astype(str).values
        )
        label = label_map.reindex(regulon_score.columns)
    else:
        if regulon_score.shape[1] != adata_RNA.n_obs:
            raise ValueError(
                "Cannot align labels: no 'barcode' column in adata_RNA.obs and "
                "number of regulon_score columns does not match adata_RNA.n_obs."
            )
        label = pd.Series(
            adata_RNA.obs['label'].astype(str).values,
            index=regulon_score.columns
        )

    if label.isna().any():
        missing = label.index[label.isna()].tolist()[:5]
        raise ValueError(
            f"Some regulon_score columns could not be matched to adata_RNA labels. "
            f"Example missing columns: {missing}"
        )

    if celltype_1 not in set(label.values):
        raise ValueError(f"{celltype_1} not found in adata_RNA.obs['label']")
    if celltype_2 not in set(label.values):
        raise ValueError(f"{celltype_2} not found in adata_RNA.obs['label']")

    idx1 = label.index[label == celltype_1]
    idx2 = label.index[label == celltype_2]

    X = regulon_score.loc[:, idx1]
    Y = regulon_score.loc[:, idx2]

    out = []

    # ------------------------------------------------------------
    # 2. Loop over TFs
    # ------------------------------------------------------------
    for tf in regulon_score.index:
        x = np.asarray(X.loc[tf], dtype=float)
        y = np.asarray(Y.loc[tf], dtype=float)

        # Remove non-finite values explicitly
        x = x[np.isfinite(x)]
        y = y[np.isfinite(y)]

        n1 = len(x)
        n2 = len(y)

        if n1 == 0 or n2 == 0:
            out.append([
                tf, 0.0, 1.0, np.nan, np.nan, np.nan, n1, n2,
                "one_group_empty"
            ])
            continue

        mean_x = np.mean(x)
        mean_y = np.mean(y)
        mean_diff = mean_x - mean_y

        # Need at least 2 observations per group for sample variance / t-test
        if n1 < 2 or n2 < 2:
            out.append([
                tf, 0.0, 1.0, mean_diff, np.nan, np.nan, n1, n2,
                "at_least_one_group_too_small"
            ])
            continue

        var_x = np.var(x, ddof=1)
        var_y = np.var(y, ddof=1)
        sd_x = np.sqrt(var_x)
        sd_y = np.sqrt(var_y)

        # Standard pooled SD for Cohen's d
        pooled_var_num = (n1 - 1) * var_x + (n2 - 1) * var_y
        pooled_var_den = n1 + n2 - 2

        if pooled_var_den <= 0:
            sd_pooled = np.nan
            cohens_d = np.nan
        else:
            pooled_var = pooled_var_num / pooled_var_den
            sd_pooled = np.sqrt(max(pooled_var, 0.0))

            if sd_pooled < var_eps:
                cohens_d = 0.0 if abs(mean_diff) < var_eps else np.sign(mean_diff) * np.inf
            else:
                cohens_d = mean_diff / sd_pooled

                if use_hedges_g and np.isfinite(cohens_d):
                    df = n1 + n2 - 2
                    J = 1.0 - (3.0 / (4.0 * df - 1.0)) if df > 1 else 1.0
                    cohens_d = cohens_d * J

        # Welch t-test
        if var_x < var_eps or var_y < var_eps:
            t_stat = 0.0
            log_p = 0.0 # log(1) 
            note = "at_least_one_group_nearly_constant"
        else:
            se2 = var_x / n1 + var_y / n2
            t_stat = mean_diff / np.sqrt(se2)
			# Welch-Satterthwaite degrees of freedom
            df_num = se2 ** 2
            df_den = (var_x ** 2) / ((n1 ** 2) * (n1 - 1)) + (var_y ** 2) / ((n2 ** 2) * (n2 - 1))
            df = df_num / df_den

            # two-sided log p-value
            #log_p = np.log(2.0) + stats.t.logsf(abs(t_stat), df)
            log_p = welch_log_p_two_sided(t_stat, df, mp_dps=100)
            t_stat = np.nan_to_num(t_stat, nan=0.0, posinf=0.0, neginf=0.0)
            log_p = np.nan_to_num(log_p, nan=0.0, posinf=0.0, neginf=-np.inf)

            note = ""
        out.append([
            tf, t_stat, log_p, mean_diff, cohens_d, sd_pooled, n1, n2, note
        ])

    # ------------------------------------------------------------
    # 3. Output
    # ------------------------------------------------------------
    t_test_results = pd.DataFrame(
        out,
        columns=[
            'TF', 't_stat', 'log_p', 'mean_diff', 'cohens_d',
            'sd_pooled', 'n1', 'n2', 'note'
        ]
    ).set_index('TF')

    t_test_results["log_p"] = t_test_results["log_p"].astype(float)
    t_test_results['log_adj_p'] = bh_adjust_logp(
            t_test_results['log_p'].values)

    t_test_results['log10_p'] = (t_test_results['log_p'] / np.log(10.0) )

    t_test_results['log10_adj_p'] = (t_test_results['log_adj_p'] / np.log(10.0) )

    t_test_results['neg_log10_p'] = -t_test_results['log10_p']
    t_test_results['neg_log10_adj_p'] = -t_test_results['log10_adj_p']

    t_test_results['signed_log10FDR'] = (np.sign(t_test_results['t_stat']) * t_test_results['neg_log10_adj_p'])

    t_test_results['celltype_1'] = celltype_1
    t_test_results['celltype_2'] = celltype_2
    t_test_results['effect_name'] = 'hedges_g' if use_hedges_g else 'cohens_d'

    return t_test_results


def heatmap_cluster(regulon_score,adata_RNA,save,outdir):
    import seaborn as sns
    import matplotlib.pyplot as plt
    import numpy as np
    from scipy.stats import zscore
# Generate random data for the heatmap
    Vars=regulon_score.var(axis=1)
    regulon_score=regulon_score.loc[regulon_score.index[Vars>0]]
    z_scores = zscore(regulon_score, axis=1)
    z_scores1=z_scores.values
    label=adata_RNA.obs['label'].values
    labelset=set(label)
    idx=0
    for labeltemp in labelset:
        index=(label==labeltemp)
        z_scores1[:,idx:idx+index.sum()]=z_scores[z_scores.columns[index]].values
        idx=idx+index.sum()
    z_scores1[z_scores1<-2]=-2
    z_scores1[z_scores1>2]=2
# Set up the figure size
    plt.figure(figsize=(8, 6))
    sns.clustermap(z_scores1, row_cluster=True, col_cluster=False)
    plt.xlabel('Columns')
    plt.ylabel('Rows')
    if save==True:
        plt.savefig(outdir+"heatmap_activity.png", format='png', bbox_inches='tight')
    # Finally, display the plot
    plt.show()
    
def box_comp(TFName,adata_RNA,celltype1,celltype2,datatype,regulon_score,save,outdir):
    import numpy as np
    data=np.zeros(regulon_score.shape[1])
    if datatype=='activity':
        TFexp=regulon_score.loc[TFName].values
    if datatype=='expression':
        data0=pd.DataFrame(adata_RNA.X.toarray().T,index=adata_RNA.var['gene_ids'].values,columns=adata_RNA.obs['barcode'].values)
        TFexp=data0.loc[TFName].values
    label=adata_RNA.obs['label'].values
    if type(label[0]) in [np.int64,np.int32,np.float64,np.float32]:
        label=[str(label[i]) for i in range(len(label))]
    if celltype1=='Others':
        G2=TFexp[np.array(label)==celltype2]
        G1=TFexp[np.array(label)!=celltype2]
    elif celltype2=='Others':
        G1=TFexp[np.array(label)==celltype1]
        G2=TFexp[np.array(label)!=celltype1]
    else:
        G1=TFexp[np.array(label)==celltype1]
        G2=TFexp[np.array(label)==celltype2]
    import seaborn as sns
    import matplotlib.pyplot as plt
    import numpy as np
    # Combine the vectors into a single list
    data = [G1, G2]
    # Set up the figure size and style
    plt.figure(figsize=(4, 3))
    sns.set_style("white")
    # Create a list of colors for each violin
    colors = ["#b2103e", "#22b6ed"]
    # Plot the violin plot with different colors for each violin
    sns.violinplot(data=data, palette=colors)
    # Add box plots to the violin plot
    sns.boxplot(data=data, color="white", width=0.15)
# Customize the plot
    plt.xlabel('Violins')
    plt.ylabel('Values')
# Rename x-axis labels
    plt.xticks([0, 1], [celltype1, celltype2])
    if save==True:
        plt.savefig(outdir+"box_plot_"+TFName+'_'+datatype+'_'+celltype1+'_'+celltype2+".png", format='png', bbox_inches='tight')
# Finally, display the plot
    plt.show()
