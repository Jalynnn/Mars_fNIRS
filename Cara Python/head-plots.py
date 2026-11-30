import warnings
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar
from scipy.spatial import ConvexHull
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path
from matplotlib.lines import Line2D

warnings.filterwarnings('ignore')

# Force DejaVu Sans so bold title vs. normal labels renders consistently
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
plt.rcParams['font.weight'] = 'normal'
plt.rcParams['axes.titleweight'] = 'normal'
plt.rcParams['axes.labelweight'] = 'normal'

# =============================================================================
# 1. LOAD DATA & MERGE DEBRIEF-CODED SIGNED CERTAINTY
# =============================================================================
demo = pd.read_csv('fnirs_demographics_spy_V5.csv')
bio_map = demo.set_index('participant_id')['biosex'].map({1: 'Female', 2: 'Male'}).to_dict()
aal = pd.read_csv('Cortical_41Channels_MNI_Atlas_Key_AAL3_Pooled.csv')
t1 = pd.read_csv('Track1_Channel_Long_Table.csv')
xwalk = pd.read_excel('id-correspondance-lab.xlsx', sheet_name='Sheet1')
codes = pd.read_csv('spy_discernment_codes_v4.csv')

# Map 7-digit testbed IDs (including Additional IDs) to sequential Participant_ID
tb_to_pid = {}
for _, r in xwalk.iterrows():
    if pd.notna(r['testbed id']) and pd.notna(r['pid']):
        tb_to_pid[int(r['testbed id'])] = int(r['pid'])
    if pd.notna(r['Additional ids']) and pd.notna(r['pid']):
        tb_to_pid[int(r['Additional ids'])] = int(r['pid'])

codes['Participant_ID'] = codes['pid'].map(tb_to_pid)
sc_v4_map = codes.set_index('Participant_ID')['signed_certainty'].to_dict()

# Filter to TaskMatched baseline and HbO / HbR only
tm = t1[(t1['Baseline_Type'] == 'TaskMatched') & (t1['Chromophore'].isin(['HBO', 'HBR']))].copy()
tm['Biosex_Dummy'] = tm['Participant_ID'].map(bio_map)
tm['SC_v4_Raw'] = tm['Participant_ID'].map(sc_v4_map)
valid_sc = tm[['Participant_ID', 'SC_v4_Raw']].drop_duplicates().dropna()
tm['SC_v4_Centered'] = tm['SC_v4_Raw'] - valid_sc['SC_v4_Raw'].mean()

# =============================================================================
# 2. ATLAS & A PRIORI REGION MAPPINGS
# =============================================================================
ch_to_roi = aal.set_index('Channel')['Pooled_ROI_Code'].to_dict()
roi_n_chs = aal.groupby('Pooled_ROI_Code')['Channel'].count().to_dict()
multi_ch_rois = {k for k, v in roi_n_chs.items() if v > 1}
roi_to_chs = aal.groupby('Pooled_ROI_Code')['Channel'].apply(
    lambda s: sorted(s.astype(int).tolist())
).to_dict()
tm['Pooled_ROI_Code'] = tm['Channel'].map(ch_to_roi)

fine_ch_map = {
    1: 'L_mRPFC', 2: 'L_mRPFC', 3: 'L_mRPFC', 8: 'L_mRPFC',
    4: 'L_latRPFC_antDLPFC', 5: 'L_latRPFC_antDLPFC', 6: 'L_latRPFC_antDLPFC',
    7: 'Mid_R_mRPFC', 9: 'L_antSFG_dmPFC', 10: 'L_antSFG_dmPFC',
    11: 'R_mRPFC', 12: 'R_mRPFC', 13: 'R_mRPFC', 14: 'R_mRPFC',
    15: 'R_latRPFC_antDLPFC', 16: 'R_latRPFC_antDLPFC', 17: 'R_latRPFC_antDLPFC',
    18: 'R_antSFG_dmPFC', 19: 'R_antSFG_dmPFC',
    20: 'L_STG_MTG', 21: 'L_IFG', 22: 'L_pSTG', 23: 'L_TPJ_AG_Border', 24: 'L_Auditory_Operc',
    25: 'L_IPL_antSMG', 26: 'L_Premotor_vPM', 27: 'L_Sensorimotor', 28: 'L_IPL_SMG_AG', 29: 'L_Sensorimotor',
    30: 'R_IFG', 31: 'R_STG_MTG', 32: 'R_pSTG', 33: 'R_TPJ_AG_Border', 34: 'R_Premotor_vPM',
    35: 'R_Auditory_Operc', 36: 'R_IPL_antSMG', 37: 'R_Sensorimotor', 38: 'R_IPL_SMG_AG', 39: 'R_Sensorimotor',
    40: 'R_postDLPFC', 41: 'R_Premotor_dPM'
}

apriori_fine = {
    'spam_pop_up': ['R_latRPFC_antDLPFC', 'R_postDLPFC', 'R_IFG', 'R_TPJ_AG_Border'],
    'tricorder_switch_true': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_TPJ_AG_Border', 'L_IPL_antSMG', 'L_IPL_SMG_AG', 'R_TPJ_AG_Border', 'R_IPL_antSMG', 'R_IPL_SMG_AG'],
    'tricorder_switch_decoy': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_TPJ_AG_Border', 'L_IPL_antSMG', 'L_IPL_SMG_AG', 'R_TPJ_AG_Border', 'R_IPL_antSMG', 'R_IPL_SMG_AG'],
    'status_check': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_TPJ_AG_Border', 'L_IPL_antSMG', 'L_IPL_SMG_AG', 'R_TPJ_AG_Border', 'R_IPL_antSMG', 'R_IPL_SMG_AG'],
    'certainty_individual': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_TPJ_AG_Border', 'L_IPL_antSMG', 'L_IPL_SMG_AG', 'R_TPJ_AG_Border', 'R_IPL_antSMG', 'R_IPL_SMG_AG'],
    'certainty_consensus': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_TPJ_AG_Border', 'L_IPL_antSMG', 'L_IPL_SMG_AG', 'R_TPJ_AG_Border', 'R_IPL_antSMG', 'R_IPL_SMG_AG'],
    'planning_individual': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_IFG'],
    'enroute_true_site_sitelocked': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_IFG'],
    'enroute_decoy_site_sitelocked': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_IFG'],
    'enroute_first_site_timelocked': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_IFG'],
    'planning_team': ['L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC', 'L_IFG', 'L_TPJ_AG_Border', 'R_TPJ_AG_Border', 'L_STG_MTG', 'L_pSTG', 'L_Auditory_Operc', 'R_STG_MTG', 'R_pSTG', 'R_Auditory_Operc'],
    'at_decoy_site_sitelocked': ['R_latRPFC_antDLPFC', 'R_postDLPFC', 'R_IFG', 'L_TPJ_AG_Border', 'L_IPL_antSMG', 'L_IPL_SMG_AG', 'R_TPJ_AG_Border', 'R_IPL_antSMG', 'R_IPL_SMG_AG'],
    'at_first_site_timelocked': ['R_latRPFC_antDLPFC', 'R_postDLPFC', 'R_IFG', 'R_TPJ_AG_Border'],
    'at_true_site_sitelocked': ['L_IPL_SMG_AG', 'R_IPL_SMG_AG', 'L_latRPFC_antDLPFC', 'R_latRPFC_antDLPFC'],
}

apriori_pooled_multi = {
    'spam_pop_up': ['R_Frontal_Mid_2', 'R_IPL_TPJ_AG'],
    'tricorder_switch_true': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2', 'L_IPL_TPJ_AG', 'R_IPL_TPJ_AG'],
    'tricorder_switch_decoy': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2', 'L_IPL_TPJ_AG', 'R_IPL_TPJ_AG'],
    'status_check': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2', 'L_IPL_TPJ_AG', 'R_IPL_TPJ_AG'],
    'certainty_individual': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2', 'L_IPL_TPJ_AG', 'R_IPL_TPJ_AG'],
    'certainty_consensus': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2', 'L_IPL_TPJ_AG', 'R_IPL_TPJ_AG'],
    'planning_individual': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2'],
    'enroute_true_site_sitelocked': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2'],
    'enroute_decoy_site_sitelocked': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2'],
    'enroute_first_site_timelocked': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2'],
    'planning_team': ['L_Frontal_Mid_2', 'R_Frontal_Mid_2', 'L_IPL_TPJ_AG', 'R_IPL_TPJ_AG', 'L_Temporal_Sup', 'R_Temporal_Sup'],
    'at_decoy_site_sitelocked': ['R_Frontal_Mid_2', 'L_IPL_TPJ_AG', 'R_IPL_TPJ_AG'],
    'at_first_site_timelocked': ['R_Frontal_Mid_2', 'R_IPL_TPJ_AG'],
    'at_true_site_sitelocked': ['L_IPL_TPJ_AG', 'R_IPL_TPJ_AG', 'L_Frontal_Mid_2', 'R_Frontal_Mid_2'],
}

# =============================================================================
# 3. PRECISION-WEIGHTED LME / WLS MODELS & BH-FDR CORRECTION
# =============================================================================
def fit_weighted_lme(y, X, groups, w, method='ML'):
    n, p = X.shape
    uniq_g, inv_g = np.unique(groups, return_inverse=True)
    g_indices = [np.where(inv_g == k)[0] for k in range(len(uniq_g))]

    def profile_obj(log_gamma):
        gamma = np.exp(log_gamma) if log_gamma > -30 else 0.0
        XtVinvX = np.zeros((p, p))
        XtVinvy = np.zeros(p)
        ytVinvy = 0.0
        logdetV = 0.0
        for idx in g_indices:
            wk = w[idx]; Xk = X[idx]; yk = y[idx]
            sw = np.sum(wk)
            denom = 1.0 + gamma * sw
            logdetV += -np.sum(np.log(wk)) + np.log(denom)
            wX = wk[:, None] * Xk
            wy = wk * yk
            s_wX = np.sum(wX, axis=0)
            s_wy = np.sum(wy)
            c = gamma / denom
            XtVinvX += Xk.T @ wX - c * np.outer(s_wX, s_wX)
            XtVinvy += Xk.T @ wy - c * s_wX * s_wy
            ytVinvy += np.dot(yk, wy) - c * (s_wy ** 2)
        beta = np.linalg.solve(XtVinvX, XtVinvy)
        quad = ytVinvy - np.dot(beta, XtVinvy)
        if method == 'REML':
            df_r = n - p
            sigma2 = max(quad / df_r, 1e-15)
            _, logdet_xvx = np.linalg.slogdet(XtVinvX)
            nll = 0.5 * (df_r * np.log(2 * np.pi * sigma2) + logdetV + logdet_xvx + df_r)
        else:
            sigma2 = max(quad / n, 1e-15)
            nll = 0.5 * (n * np.log(2 * np.pi * sigma2) + logdetV + n)
        return nll, beta, sigma2, XtVinvX, gamma

    res_opt = minimize_scalar(lambda lg: profile_obj(lg)[0], bounds=(-30, 15), method='bounded')
    nll0 = profile_obj(-35.0)[0]
    best_lg = -35.0 if nll0 <= res_opt.fun else res_opt.x
    nll, beta, sigma2, XtVinvX, gamma = profile_obj(best_lg)
    cov_beta = sigma2 * np.linalg.inv(XtVinvX)
    se_beta = np.sqrt(np.diag(cov_beta))
    tau2 = gamma * sigma2
    df_resid = n - p
    t_vals = beta / se_beta
    p_vals = 2.0 * stats.t.sf(np.abs(t_vals), df=df_resid)
    icc = tau2 / (tau2 + sigma2) if (tau2 + sigma2) > 0 else 0.0
    return t_vals, p_vals, df_resid, sigma2, icc


def compute_models(df_in, rq='RQ1', level='Channel'):
    rows = []
    unit_col = 'Channel' if level == 'Channel' else 'Pooled_ROI_Code'
    if rq == 'RQ1':
        pred = 'Team_Perf_Dummy'
        req = ['Beta', 'SE', 'Team_Perf_Dummy', 'Age_Centered', 'Biosex_Dummy', 'Second_Dest_Dummy', 'Session_ID']
        min_n, fit_method = 6, 'REML'
    else:
        pred = 'SC_v4_Centered'
        req = ['Beta', 'SE', 'SC_v4_Centered', 'Time_Centered', 'Age_Centered', 'Biosex_Dummy', 'Second_Dest_Dummy', 'Session_ID']
        min_n, fit_method = 7, 'ML'

    for (contrast, chrom, unit), g in df_in.groupby(['Task_Contrast', 'Chromophore', unit_col]):
        g = g.dropna(subset=req).copy()
        n_sub = len(g)
        if n_sub < min_n:
            continue
        if rq == 'RQ2' and g[pred].nunique() < 3:
            continue
        if rq == 'RQ1' and g[pred].nunique() < 2:
            continue
        n_dyads = g['Session_ID'].nunique()
        n_pairs = n_sub - n_dyads
        raw_w = 1.0 / np.maximum(g['SE'].values ** 2, 1e-6)
        w_vec = raw_w / raw_w.mean()
        terms = [pred, 'Age_Centered']
        if rq == 'RQ2':
            terms.insert(1, 'Time_Centered')
        if g['Biosex_Dummy'].nunique() > 1:
            terms.append('C(Biosex_Dummy)')
        if g['Second_Dest_Dummy'].nunique() > 1:
            terms.append('C(Second_Dest_Dummy)')
        f_str = "Beta ~ " + " + ".join(terms)
        try:
            m_wls = smf.wls(f_str, data=g, weights=w_vec).fit()
            if m_wls.df_resid <= 0 or pred not in m_wls.params.index:
                continue
            p_idx = list(m_wls.params.index).index(pred)
            use_lme = (n_pairs >= 10)
            if use_lme:
                t_l, p_l, df_l, mse_l, icc_l = fit_weighted_lme(
                    g['Beta'].values, m_wls.model.exog, g['Session_ID'].values, w_vec, method=fit_method
                )
                if mse_l < 1e-3 or icc_l > 0.95:
                    use_lme = False
            t_est = t_l[p_idx] if use_lme else m_wls.tvalues[pred]
            p_est = p_l[p_idx] if use_lme else m_wls.pvalues[pred]
            df_est = df_l if use_lme else int(m_wls.df_resid)
            in_ap = (
                (fine_ch_map[int(unit)] in apriori_fine.get(contrast, []))
                if level == 'Channel'
                else (unit in apriori_pooled_multi.get(contrast, []))
            )
            rows.append({
                'Condition_Contrast': contrast,
                'Task_Contrast': contrast,
                'Chromophore': chrom,
                unit_col: int(unit) if level == 'Channel' else unit,
                't_Stat': t_est,
                't_SC': t_est,
                'p_SC': p_est,
                'df': df_est,
                'In_APriori': in_ap,
                'p_FDR_SC': np.nan,
                'p_FDR_APriori': np.nan
            })
        except Exception:
            pass

    df = pd.DataFrame(rows)
    if level == 'ROI':
        df = df[df['df'] >= 5].copy()
    for (contrast, chrom), idx in df.groupby(['Condition_Contrast', 'Chromophore']).groups.items():
        df.loc[idx, 'p_FDR_SC'] = multipletests(df.loc[idx, 'p_SC'].values, method='fdr_bh')[1]
    if level == 'Channel':
        df = df[df['df'] >= 5].copy()
    for (contrast, chrom), idx in df[df['In_APriori']].groupby(['Condition_Contrast', 'Chromophore']).groups.items():
        df.loc[idx, 'p_FDR_APriori'] = multipletests(df.loc[idx, 'p_SC'].values, method='fdr_bh')[1]
    return df


# Build Multi-Channel AAL3 ROI table
tm_multi = tm[tm['Pooled_ROI_Code'].isin(multi_ch_rois)].copy()
pooled_tbl = tm_multi.groupby(
    ['Participant_ID', 'Session_ID', 'Baseline_Type', 'Task_Contrast', 'Timescale', 'Chromophore', 'Pooled_ROI_Code'],
    as_index=False
).agg(
    Beta=('Beta', 'mean'),
    SE=('SE', 'mean'),
    Age_Centered=('Age_Centered', 'first'),
    Biosex_Dummy=('Biosex_Dummy', 'first'),
    Team_Perf_Dummy=('Team_Perf_Dummy', 'first'),
    SC_v4_Centered=('SC_v4_Centered', 'first'),
    Time_Centered=('Time_Centered', 'first'),
    Second_Dest_Dummy=('Second_Dest_Dummy', 'first'),
)

df_rq1_ch = compute_models(tm, 'RQ1', 'Channel')
df_rq1_roi = compute_models(pooled_tbl, 'RQ1', 'ROI')
df_rq2_ch = compute_models(tm, 'RQ2', 'Channel')

rq2_ch_sig = pd.read_csv('RQ2_SignedCertV4_Channel_All_Significant.csv')
rq2_ch_sig = rq2_ch_sig[rq2_ch_sig['Chromophore'].isin(['HBO', 'HBR'])].copy()
rq2_roi_sig = pd.read_csv('RQ2_SignedCertV4_MultiCh_ROI_All_Significant.csv')
rq2_roi_sig = rq2_roi_sig[rq2_roi_sig['Chromophore'].isin(['HBO', 'HBR'])].copy()

# =============================================================================
# 4. 3D MNI -> 2D AZIMUTHAL HEAD PROJECTION & TOPOGRAPHIC PLOTTING
# =============================================================================
ch_coords = aal[['Channel', 'MNI_X', 'MNI_Y', 'MNI_Z', 'Pooled_ROI_Code']].copy()
ch_coords['Patch'] = ch_coords['Channel'].apply(
    lambda c: 'PFC' if c <= 19 else ('L_TP' if c <= 29 else 'R_TP')
)

cx, cy, cz = 0.0, -12.0, 5.0
dx = ch_coords['MNI_X'].values - cx
dy = ch_coords['MNI_Y'].values - cy
dz = ch_coords['MNI_Z'].values - cz
r3d = np.sqrt(dx**2 + dy**2 + dz**2)
theta = np.arccos(np.clip(dz / np.maximum(r3d, 1e-6), -1.0, 1.0))
phi = np.arctan2(dy, dx)
r2d = (theta / (np.pi * 0.56)) * 0.78
ch_coords['hx'] = r2d * np.cos(phi) * 0.96
ch_coords['hy'] = r2d * np.sin(phi) * 1.02
ch_xy = ch_coords.set_index('Channel')[['hx', 'hy']].to_dict('index')


def get_expanded_hull_path(pts, expand=0.055):
    hull = ConvexHull(pts)
    verts = pts[hull.vertices]
    centroid = verts.mean(axis=0)
    dirs = verts - centroid
    norms = np.linalg.norm(dirs, axis=1, keepdims=True)
    return Path(verts + (dirs / np.maximum(norms, 1e-6)) * expand)


patch_hulls = {p: get_expanded_hull_path(grp[['hx', 'hy']].values) for p, grp in ch_coords.groupby('Patch')}
gx = np.linspace(-1.05, 1.05, 220)
gy = np.linspace(-1.15, 1.20, 240)
GX, GY = np.meshgrid(gx, gy)
grid_pts = np.column_stack([GX.ravel(), GY.ravel()])

rx, ry = 0.85, 0.98
head_mask = ((GX / rx) ** 2 + (GY / ry) ** 2) <= 1.0
shade = np.clip(1.0 - 0.52 * ((GX + 0.08) / rx) ** 2 - 0.48 * ((GY - 0.12) / ry) ** 2, 0.36, 0.94)
head_rgba = np.zeros((*GX.shape, 4))
head_rgba[head_mask, :3] = shade[head_mask, None]
head_rgba[head_mask, 3] = 1.0
patch_masks = {p: path.contains_points(grid_pts).reshape(GX.shape) & head_mask for p, path in patch_hulls.items()}


def idw_interpolate(xs, ys, vs, GX, GY, power=2.2, eps=0.04):
    num = np.zeros_like(GX)
    den = np.zeros_like(GX)
    for x0, y0, v0 in zip(xs, ys, vs):
        d2 = (GX - x0)**2 + (GY - y0)**2 + eps**2
        w = 1.0 / (d2 ** (power / 2.0))
        num += w * v0
        den += w
    return num / den


def draw_roi_contour(ax, ch_list_roi, roi_t_val, vmin=-4.5, vmax=4.5, cmap_name='jet', radius=0.095):
    pts = [(ch_xy[c]['hx'], ch_xy[c]['hy']) for c in ch_list_roi if c in ch_xy]
    if not pts:
        return
    field = np.zeros_like(GX)
    for x0, y0 in pts:
        field += np.exp(-((GX - x0)**2 + (GY - y0)**2) / (2.0 * (radius * 0.62)**2))
    cmap_obj = plt.get_cmap(cmap_name)
    norm_val = np.clip((roi_t_val - vmin) / (vmax - vmin), 0.0, 1.0)
    roi_color = cmap_obj(norm_val)
    ax.contour(GX, GY, field, levels=[0.35], colors=['white'], linewidths=3.6, linestyles='solid', zorder=4)
    ax.contour(GX, GY, field, levels=[0.35], colors=['#1a1a1a'], linewidths=2.5, linestyles='solid', zorder=4.5)
    ax.contour(GX, GY, field, levels=[0.35], colors=[roi_color], linewidths=2.0, linestyles='--', zorder=5)


def draw_head_map(ax, ch_t_dict, sig_ch_list, sig_roi_t_list, vmin=-4.5, vmax=4.5, cmap='jet'):
    # Ears and nose
    ax.add_patch(patches.Ellipse((-0.87, -0.02), 0.14, 0.34, facecolor='#a8a8a8', edgecolor='#777777', lw=0.7, zorder=1))
    ax.add_patch(patches.Ellipse((0.87, -0.02), 0.14, 0.34, facecolor='#a8a8a8', edgecolor='#777777', lw=0.7, zorder=1))
    ax.add_patch(patches.Polygon(np.array([[-0.13, 0.92], [0.0, 1.15], [0.13, 0.92]]),
                                 closed=True, facecolor='#b5b5b5', edgecolor='#888888', lw=0.7, zorder=1))
    ax.imshow(head_rgba, extent=[gx[0], gx[-1], gy[0], gy[-1]], origin='lower', zorder=2)

    # Interpolate each optode patch independently
    for p_name in ['PFC', 'L_TP', 'R_TP']:
        sub_ch = ch_coords[ch_coords['Patch'] == p_name]
        xs, ys, vs = [], [], []
        for _, row in sub_ch.iterrows():
            c = int(row['Channel'])
            if c in ch_t_dict and np.isfinite(ch_t_dict[c]):
                xs.append(row['hx']); ys.append(row['hy']); vs.append(ch_t_dict[c])
        if len(xs) == 0:
            continue
        Z = idw_interpolate(xs, ys, vs, GX, GY)
        Z_masked = np.ma.masked_where(~patch_masks[p_name], Z)
        ax.imshow(Z_masked, extent=[gx[0], gx[-1], gy[0], gy[-1]], origin='lower',
                  cmap=cmap, vmin=vmin, vmax=vmax, zorder=3, interpolation='bilinear')

    # Draw FDR-significant multi-channel ROI contours
    for roi_code, roi_t_signed in sig_roi_t_list:
        full_chs_in_roi = roi_to_chs.get(roi_code, [])
        draw_roi_contour(ax, full_chs_in_roi, roi_t_signed, vmin=vmin, vmax=vmax, cmap_name=cmap, radius=0.095)

    # Draw FDR-significant channel stars
    for c in sig_ch_list:
        if c in ch_xy:
            ax.scatter(ch_xy[c]['hx'], ch_xy[c]['hy'], s=210, marker='*',
                       facecolors='black', edgecolors='white', linewidths=0.85, zorder=6)

    ax.set_xlim(-1.02, 1.02)
    ax.set_ylim(-1.08, 1.20)
    ax.set_aspect('equal')
    ax.axis('off')


chrono_order = [
    ('planning_individual', 'Indiv.\nPlan'),
    ('planning_team', 'Team\nPlan'),
    ('certainty_individual', 'Indiv.\nCert.'),
    ('certainty_consensus', 'Team\nCons.'),
    ('spam_pop_up', 'Spam\nPop-Up'),
    ('status_check', 'Status\nReport'),
    ('tricorder_switch_decoy', 'Switch\nDecoy'),
    ('enroute_first_site_timelocked', 'En Route\n1st Site'),
    ('at_first_site_timelocked', 'At 1st\nSite'),
    ('enroute_decoy_site_sitelocked', 'En Route\nDecoy'),
    ('at_decoy_site_sitelocked', 'At Decoy\nSite'),
    ('enroute_true_site_sitelocked', 'En Route\nTrue'),
    ('at_true_site_sitelocked', 'At True\nSite'),
]

chrom_rows = [
    ('HBO', r'$\Delta$HbO', 1.0),
    ('HBR', r'$-\Delta$HbR' + '\n(reversed)', -1.0),
]


def build_tier_figure(df_t, df_ch_sig, df_roi_sig, fdr_col, title, cbar_label, out_path, vlim=4.5):
    sig_ch = df_ch_sig[df_ch_sig[fdr_col] < 0.05]
    sig_roi = df_roi_sig[df_roi_sig[fdr_col] < 0.05]
    active_contrasts = set(sig_ch['Condition_Contrast'].unique()) | set(sig_roi['Condition_Contrast'].unique())
    cols = [(c, lbl) for c, lbl in chrono_order if c in active_contrasts]
    n_cols = len(cols)

    fig_w = max(7.4, 2.25 * n_cols + 2.5)
    fig, axes = plt.subplots(2, n_cols, figsize=(fig_w, 5.5), dpi=300)
    if n_cols == 1:
        axes = axes[:, None]
    fig.patch.set_facecolor('white')

    left_m = 0.16 if n_cols <= 3 else (0.13 if n_cols == 4 else 0.10)
    right_m = 0.84 if n_cols <= 3 else (0.86 if n_cols == 4 else 0.89)
    plt.subplots_adjust(left=left_m, right=right_m, top=0.80, bottom=0.14, wspace=0.04, hspace=0.08)

    for r, (chrom, r_label, sign_mult) in enumerate(chrom_rows):
        for c, (contrast, c_label) in enumerate(cols):
            ax = axes[r, c]
            sub_t = df_t[(df_t['Task_Contrast'] == contrast) & (df_t['Chromophore'] == chrom)]
            ch_t_dict = dict(zip(sub_t['Channel'].astype(int), sub_t['t_Stat'] * sign_mult))
            chs = sig_ch[(sig_ch['Condition_Contrast'] == contrast) & (sig_ch['Chromophore'] == chrom)]['Channel'].astype(int).tolist()
            sub_rois = sig_roi[(sig_roi['Condition_Contrast'] == contrast) & (sig_roi['Chromophore'] == chrom)]
            roi_t_list = [(row['Pooled_ROI_Code'], float(row['t_SC']) * sign_mult) for _, row in sub_rois.iterrows()]

            draw_head_map(ax, ch_t_dict, chs, roi_t_list, vmin=-vlim, vmax=vlim)
            if r == 0:
                ax.set_title(c_label, fontsize=12, fontweight='normal', pad=8)
            if c == 0:
                ax.text(-1.22, 0.0, r_label, fontsize=12.5, fontweight='normal',
                        ha='right', va='center', transform=ax.transData)

    cbar_left = right_m + 0.025
    cbar_w = 0.024 if n_cols <= 3 else (0.020 if n_cols == 4 else 0.016)
    cbar_ax = fig.add_axes([cbar_left, 0.22, cbar_w, 0.52])
    sm = plt.cm.ScalarMappable(cmap='jet', norm=plt.Normalize(vmin=-vlim, vmax=vlim))
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=cbar_ax)
    cbar.set_ticks([-vlim, 0, vlim])
    cbar.set_ticklabels([f'{-vlim:.1f}', '0', f'+{vlim:.1f}'])
    cbar.ax.tick_params(labelsize=10.5)
    cbar.set_label(cbar_label, fontsize=10.5, fontweight='normal', labelpad=8)

    legend_elements = [
        Line2D([0], [0], marker='*', color='w', label='FDR-corrected Significant Channel',
               markerfacecolor='black', markeredgecolor='white', markersize=15),
        Line2D([0], [0], color='black', lw=2.2, ls='--', label='FDR-corrected Significant ROI'),
    ]
    fig.legend(handles=legend_elements, loc='lower center', ncol=2, frameon=False,
               fontsize=10.5, bbox_to_anchor=(0.48, 0.02))
    fig.suptitle(title, fontsize=13.5, fontweight='bold', y=0.95)

    plt.savefig(out_path, dpi=300, facecolor='white')
    plt.close(fig)
    print(f"Saved {out_path} ({n_cols} columns)")


# =============================================================================
# 5. EXPORT ALL FOUR FIGURES
# =============================================================================
build_tier_figure(
    df_rq1_ch, df_rq1_ch, df_rq1_roi, 'p_FDR_APriori',
    'Team Discernment (RQ1): A Priori Confirmatory Results (HbO & HbR)',
    't-stat (Red = Higher Team Discernment)',
    'Fig_RQ1_APriori_Final_v2.png'
)
build_tier_figure(
    df_rq1_ch, df_rq1_ch, df_rq1_roi, 'p_FDR_SC',
    'Team Discernment (RQ1): Whole-Cap Exploratory Results (HbO & HbR)',
    't-stat (Red = Higher Team Discernment)',
    'Fig_RQ1_Exploratory_Final_v2.png'
)
build_tier_figure(
    df_rq2_ch, rq2_ch_sig, rq2_roi_sig, 'p_FDR_APriori',
    'Individual Discernment (RQ2): A Priori Confirmatory Results (HbO & HbR)',
    't-stat (Red = Higher Individual Discernment)',
    'Fig_RQ2_APriori_Final_v2.png'
)
build_tier_figure(
    df_rq2_ch, rq2_ch_sig, rq2_roi_sig, 'p_FDR_SC',
    'Individual Discernment (RQ2): Whole-Cap Exploratory Results (HbO & HbR)',
    't-stat (Red = Higher Individual Discernment)',
    'Fig_RQ2_Exploratory_Final_v2.png'
)