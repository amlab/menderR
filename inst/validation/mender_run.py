# Original MENDER on cells.csv (Barcode, sample, x, y, type; micrometers):
# writes features (raw counts) and domains for the comparison with menderR.
# Usage: python mender_run.py <cells.csv> <out dir> <n_scales> <nn_para> <target_k>
# The __main__ guard is required: without it, on Windows, MENDER's
# multiprocessing starts processes endlessly.
import sys, time
import numpy as np, pandas as pd, anndata as ad
import MENDER


def main():
    cells_file, out, n_scales, scale, target = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
    cells = pd.read_csv(cells_file)
    adata = ad.AnnData(X=np.zeros((len(cells), 1), dtype=np.float32))
    adata.obs_names = cells['Barcode'].astype(str).values
    adata.obs['sample'] = pd.Categorical(cells['sample'].astype(str).values)
    adata.obs['ct'] = pd.Categorical(cells['type'].astype(str).values)
    adata.obs['Barcode'] = cells['Barcode'].astype(str).values
    adata.obsm['spatial'] = cells[['x', 'y']].values.astype(float)
    t0 = time.time()
    msm = MENDER.MENDER(adata, batch_obs='sample', ct_obs='ct', random_seed=666)
    msm.prepare()
    msm.set_MENDER_para(n_scales=n_scales, nn_mode='radius', nn_para=scale)
    msm.run_representation_mp(mp=1)
    t1 = time.time()
    feat = pd.DataFrame(np.asarray(msm.adata_MENDER.X), columns=msm.adata_MENDER.var_names)
    feat.insert(0, 'Barcode', msm.adata_MENDER.obs['Barcode'].values)
    feat.to_csv(out + '/mender_features.csv', index=False)
    print('resolution search:')
    msm.run_clustering_normal(target)
    t2 = time.time()
    pd.DataFrame({'Barcode': msm.adata_MENDER.obs['Barcode'].values,
                  'domain': msm.adata_MENDER.obs['MENDER'].astype(str).values}).to_csv(out + '/domains_mender.csv', index=False)
    print('categories', list(adata.obs['ct'].cat.categories))
    print('seconds representation', round(t1 - t0, 1), 'clustering', round(t2 - t1, 1))


if __name__ == '__main__':
    main()
