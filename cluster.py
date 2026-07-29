import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans, SpectralClustering
from sklearn.mixture import GaussianMixture
from sklearn.metrics import silhouette_score, calinski_harabasz_score, davies_bouldin_score
import warnings

warnings.simplefilter(action='ignore', category=FutureWarning)


class SpatialCluster:
    """
    空间聚类类，支持:
    - Leiden / Louvain / KMeans / Spectral Clustering / Gaussian Mixture
    - 支持指定 resolution / cluster_num / k
    - 支持自动搜索最佳 resolution/k (Step-wise + Silhouette/CH/DB)
    - 绘图 (Spatial / UMAP / tSNE)
    """

    def __init__(self, n_top_mets=3000, pca_n_comps=30, random_state=0):
        self.n_top_mets = n_top_mets
        self.pca_n_comps = pca_n_comps
        self.random_state = random_state

    # -----------------------
    # 预处理：normalize, log, HVG, PCA, neighbors
    # -----------------------
    def preprocess(self, adata, inplace=True):
        if not inplace:
            adata = adata.copy()
        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, n_top_genes=self.n_top_mets)
        adata = adata[:, adata.var['highly_variable']]
        sc.tl.pca(adata, n_comps=self.pca_n_comps)
        sc.pp.neighbors(adata)
        return adata

    # -----------------------
    # 内部函数：计算评分
    # -----------------------
    def _compute_scores(self, X, labels):
        """
        输入 X (embedding) 和 labels (聚类标签)
        返回 silhouette, CH_score, DB_score
        """
        labels = np.array(labels)
        if len(np.unique(labels)) <= 1:
            return np.nan, np.nan, np.nan
        sil = silhouette_score(X, labels)
        ch = calinski_harabasz_score(X, labels)
        db = davies_bouldin_score(X, labels)
        return sil, ch, db

    # -----------------------
    # Step-wise 搜索最佳 resolution / k
    # -----------------------
    def _stepwise_search(self, X, method='leiden', res_range=np.arange(0, 1.0, 0.05),
                         k_range=range(2, 10), criterion='silhouette'):
        """
        method: 'leiden', 'louvain', 'kmeans', 'spectral', 'gmm'
        返回: df_scores, best_param
        """
        scores = []
        best_score = -np.inf
        best_param = None

        for param in (res_range if method in ['leiden', 'louvain'] else k_range):
            # Leiden / Louvain
            if method == 'leiden':
                sc.tl.leiden(self.adata, resolution=param, key_added='tmp')
                labels = self.adata.obs['tmp']
            elif method == 'louvain':
                sc.tl.louvain(self.adata, resolution=param, key_added='tmp')
                labels = self.adata.obs['tmp']
            # KMeans
            elif method == 'kmeans':
                km = KMeans(n_clusters=param, random_state=self.random_state).fit(X)
                labels = km.labels_
            # Spectral
            elif method == 'spectral':
                sc_model = SpectralClustering(n_clusters=param, affinity='nearest_neighbors',
                                              assign_labels='kmeans', random_state=self.random_state)
                labels = sc_model.fit_predict(X)
            # GMM
            elif method == 'gmm':
                gmm = GaussianMixture(n_components=param, random_state=self.random_state)
                labels = gmm.fit_predict(X)
            else:
                raise ValueError("Unknown method.")

            sil, ch, db = self._compute_scores(X, labels)
            scores.append([param, sil, ch, db])

            # 按 criterion 选择最佳
            val = {'silhouette': sil, 'CH_score': ch, 'DB_score': -db}[criterion]
            if val > best_score:
                best_score = val
                best_param = param

        df_scores = pd.DataFrame(scores, columns=['param', 'silhouette', 'CH_score', 'DB_score'])
        return df_scores, best_param

    # -----------------------
    # 聚类统一接口
    # -----------------------
    def cluster(self, adata, method='leiden', resolution=None, cluster_num=None,
                k=None, auto=True, criterion='silhouette', res_range=np.arange(0.1, 1.0, 0.05),
                k_range=range(2, 10), key='clusters'):
        """
        method: 'leiden','louvain','kmeans','spectral','gmm'
        返回: adata, df_scores, best_param
        """
        self.adata = adata
        X = adata.obsm['X_pca']

        # Leiden / Louvain
        if method in ['leiden', 'louvain']:
            sc_func = sc.tl.leiden if method == 'leiden' else sc.tl.louvain
            # 指定 resolution
            if resolution:
                sc_func(adata, resolution=resolution, key_added=key)
                sil, ch, db = self._compute_scores(X, adata.obs[key])
                df_scores = pd.DataFrame([[resolution, sil, ch, db]],
                                         columns=['param', 'silhouette', 'CH_score', 'DB_score'])
                return adata, df_scores, resolution
            # 指定 cluster 数目
            elif cluster_num:
                # Step-wise 找到最接近 cluster_num 的 resolution
                for res in res_range:
                    sc_func(adata, resolution=res, key_added='tmp')
                    n_cluster = len(adata.obs['tmp'].unique())
                    if n_cluster == cluster_num:
                        sc_func(adata, resolution=res, key_added=key)
                        sil, ch, db = self._compute_scores(X, adata.obs[key])
                        df_scores = pd.DataFrame([[res, sil, ch, db]],
                                                 columns=['param', 'silhouette', 'CH_score', 'DB_score'])
                        return adata, df_scores, res
                # 若未找到 exact cluster_num，使用 step-wise + criterion
                df_scores, best_res = self._stepwise_search(X, method=method, res_range=res_range, criterion=criterion)
                sc_func(adata, resolution=best_res, key_added=key)
                return adata, df_scores, best_res
            # 自动搜索
            elif auto:
                df_scores, best_res = self._stepwise_search(X, method=method, res_range=res_range, criterion=criterion)
                sc_func(adata, resolution=best_res, key_added=key)
                return adata, df_scores, best_res

        # KMeans / Spectral / GMM
        elif method in ['kmeans', 'spectral', 'gmm']:
            param = k
            if param:
                # 指定 k
                if method == 'kmeans':
                    model = KMeans(n_clusters=param, random_state=self.random_state).fit(X)
                    labels = model.labels_
                elif method == 'spectral':
                    model = SpectralClustering(n_clusters=param, affinity='nearest_neighbors',
                                               assign_labels='kmeans', random_state=self.random_state)
                    labels = model.fit_predict(X)
                elif method == 'gmm':
                    model = GaussianMixture(n_components=param, random_state=self.random_state)
                    labels = model.fit_predict(X)
                adata.obs[key] = labels.astype(str)
                sil, ch, db = self._compute_scores(X, labels)
                df_scores = pd.DataFrame([[param, sil, ch, db]],
                                         columns=['param', 'silhouette', 'CH_score', 'DB_score'])
                return adata, df_scores, param
            elif auto:
                df_scores, best_param = self._stepwise_search(X, method=method, k_range=k_range, criterion=criterion)
                # 重新聚类
                if method == 'kmeans':
                    model = KMeans(n_clusters=best_param, random_state=self.random_state).fit(X)
                    labels = model.labels_
                elif method == 'spectral':
                    model = SpectralClustering(n_clusters=best_param, affinity='nearest_neighbors',
                                               assign_labels='kmeans', random_state=self.random_state)
                    labels = model.fit_predict(X)
                elif method == 'gmm':
                    model = GaussianMixture(n_components=best_param, random_state=self.random_state)
                    labels = model.fit_predict(X)
                adata.obs[key] = labels.astype(str)
                return adata, df_scores, best_param

        else:
            raise ValueError("Unknown method.")

    # -----------------------
    # 绘图
    # -----------------------
    # def plot(self, adata, color='clusters', title=None, save_path=None, size=20, method='spatial'):
    #     if title is None: title=color
    #     if 'spatial' in adata.obsm.keys():
    #         scale = (adata.obsm['spatial'][:,0].ptp()) / max(adata.obsm['spatial'][:,1].ptp(),1e-6)
    #         plt.rcParams['figure.figsize']=(8*scale,8)
    #         sc.pl.embedding(adata, basis='spatial', color=[color], title=title, size=size, show=False)
    #     # else:
    #     #     if method=='umap':
    #     #         sc.tl.umap(adata, copy=False)
    #     #         sc.pl.umap(adata, color=[color], title=title, size=size, show=False)
    #     #     elif method=='tsne':
    #     #         sc.tl.tsne(adata, copy=False)
    #     #         sc.pl.tsne(adata, color=[color], title=title, size=size, show=False)
    #     else:
    #         raise ValueError("No spatial coordinates found in adata.obsm['spatial']")

    #     # 保存 TIFF
    #     if save_path:
    #         os.makedirs(save_path, exist_ok=True)
    #         # 安全文件名
    #         safe_name = title.translate(str.maketrans({c:"_" for c in "(): /\\<>\"|?*"}))
    #         save_file = os.path.join(save_path, f"{safe_name}.tiff")
    #         fig.savefig(save_file, dpi=dpi, format='tiff', bbox_inches='tight', pad_inches=0)
    #         print(f"Saved: {save_file}")

    #     plt.show()
    def plot(self, adata, color='clusters', title=None, save_path=None, size=20, dpi=600, method='spatial'):
        if title is None:
            title = color

        if 'spatial' in adata.obsm.keys():
            scale = (adata.obsm['spatial'][:, 0].ptp()) / max(adata.obsm['spatial'][:, 1].ptp(), 1e-6)
            plt.rcParams['figure.figsize'] = (8 * scale, 8)

            # 返回 fig 对象
            fig = sc.pl.embedding(
                adata,
                basis='spatial',
                color=[color],
                size=size,
                show=False,
                return_fig=True
            )

        else:
            raise ValueError("No spatial coordinates found in adata.obsm['spatial']")

        # 保存 TIFF
        if save_path:
            os.makedirs(save_path, exist_ok=True)
            # 安全文件名
            safe_name = title.translate(str.maketrans({c: "_" for c in "(): /\\<>\"|?*"}))
            save_file = os.path.join(save_path, f"{safe_name}.tiff")
            fig.savefig(save_file, dpi=dpi, format='tiff', bbox_inches='tight', pad_inches=0)
            print(f"Saved: {save_file}")

        plt.show()
