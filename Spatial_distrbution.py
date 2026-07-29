import numpy as np
import pandas as pd
from sklearn.decomposition import NMF
from sklearn.decomposition import PCA
from scipy.stats import spearmanr
import os
import seaborn as sns
import matplotlib.pyplot as plt
import scanpy as sc


def find_pattern(data1, data2, cutoff=0.01, n_pattern=8):
    # 筛选显著性基因
    genes = data1.index[data1['pval_norm_fdr_bh'] < cutoff]
    data_g = data2.loc[genes].to_numpy()

    # 固定随机种子
    np.random.seed(16)

    # 使用非负矩阵分解(NMF)对数据进行模式发现
    # model = NMF(n_components=n_pattern, init='random', random_state=16, max_iter=2000)
    model = NMF(n_components=n_pattern, init='random', random_state=16, max_iter=2000, l1_ratio=0.5)
    W = model.fit_transform(data_g)
    H = model.components_

    # 构建结果数据框
    genew = pd.DataFrame(W, index=genes, columns=[f'Pattern{i + 1}' for i in range(n_pattern)])
    cellload = pd.DataFrame(H, index=[f'Pattern{i + 1}' for i in range(n_pattern)], columns=data2.columns)

    # 计算基因与模式的相关性
    genepattern = pd.DataFrame(
        {f'Pattern{i + 1}': [spearmanr(data_g[j, :], H[i, :])[0] for j in range(data_g.shape[0])] for i in
         range(n_pattern)},
        index=genes
    )

    return {
        'pattern': cellload,
        'genepattern': genepattern,
        'patternw': model.reconstruction_err_
    }


def plot_pattern(pattern, location, max_cutoff=0.9, pt_size=10, alpha_min=0.9, n_rows=1, save_dir=""):
    # Ensure the location dataframe has appropriate column names
    location.columns = ["x", "y"]

    n_patterns = pattern['pattern'].shape[0]

    # Calculate number of columns based on n_rows and total patterns
    n_cols = int(np.ceil(n_patterns / n_rows))

    # Create subplots with calculated rows and columns
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 5 * n_rows), sharex=True, sharey=True)

    # Flatten axes for easy indexing in case of multiple rows
    axes = axes.flatten()

    # Define the color map
    cmap = sns.blend_palette(["#e8e8e8", "#8B008B"], as_cmap=True)

    for i in range(n_patterns):
        feature = pattern['pattern'].iloc[i].values
        max_use = np.quantile(feature, max_cutoff)
        feature = np.clip(feature, None, max_use)

        alpha = (feature - feature.min()) / (feature.max() - feature.min()) * (1 - alpha_min) + alpha_min
        tmp = pd.DataFrame({
            "x": location["x"],
            "y": location["y"],
            "exp": feature,
            "alpha": alpha
        })

        # 创建单独的图像
        fig, ax = plt.subplots(figsize=(5, 5))
        scatter = ax.scatter(tmp["x"], tmp["y"], c=tmp["exp"], cmap=cmap, s=pt_size, alpha=tmp["alpha"])
        ax.invert_yaxis()
        ax.set_title(f"Topic {i + 1}")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel('')
        ax.set_ylabel('')
        ax.set_aspect('equal', adjustable='box')

        # 确保保存目录存在，每个 topic 存到自己的文件夹
        topic_dir = os.path.join(save_dir, f"topic{i + 1}")
        os.makedirs(topic_dir, exist_ok=True)

        # 保存为 TIFF 格式
        save_path = os.path.join(topic_dir, f"topic_{i + 1}.tiff")
        plt.savefig(save_path, dpi=600, bbox_inches='tight')
        plt.close(fig)  # 关闭当前图像，避免内存泄漏
        print(f"Saved: {save_path}")

        # plt.show()


def run_spatial_nmf_analysis(adata, sample_name, cutoff=0.05, n_pattern=15, save_base_dir=None):
    import squidpy as sq
    import os

    # 1. 计算邻居图和空间自相关
    sq.gr.spatial_neighbors(adata)
    sq.gr.spatial_autocorr(adata, mode="moran", genes=adata.var_names)

    # 2. 获取 Moran's I 和表达矩阵
    data1 = adata.uns["moranI"]
    expr = adata.X.toarray().T if hasattr(adata.X, 'toarray') else adata.X.T
    data2 = pd.DataFrame(expr, index=adata.var_names, columns=adata.obs_names)

    # 3. 非负矩阵分解提取空间模式
    result = find_pattern(data1, data2, cutoff=cutoff, n_pattern=n_pattern)

    location = pd.DataFrame(adata.obsm["spatial"])

    if save_base_dir is not None:
        save_dir = os.path.join(save_base_dir, sample_name)
        os.makedirs(save_dir, exist_ok=True)
        plot_pattern(result, location, n_rows=3, pt_size=0.5, save_dir=save_dir)

    return result


def save_spatial_plots(adata, genew, base_dir, adata_name, vmax_percentile=99, cmap=None):
    n_topics = genew.shape[1]

    for i in range(n_topics):
        topic_name = f"topic{i + 1}"
        print(f"\n🔍 {adata_name} → {topic_name}")

        # 获取当前 topic 前 5 个离子（基因名）
        top_genes = genew[f'Pattern{i + 1}'].sort_values(ascending=False).head(5)
        top_mz = top_genes.index.tolist()

        # ✅ 关键改动：使用 adata_name 动态创建目录
        topic_dir = os.path.join(base_dir, adata_name, topic_name)
        os.makedirs(topic_dir, exist_ok=True)

        for mz in top_mz:
            if mz in adata.var_names:
                color_idx = adata.var_names.get_loc(mz)
                vmax_value = np.percentile(adata.X[:, color_idx], vmax_percentile)

                fig = sc.pl.spatial(
                    adata,
                    color=mz,
                    spot_size=1,
                    show=False,
                    return_fig=True,
                    legend_loc=None,
                    colorbar_loc=None,
                    vmax=vmax_value,
                    cmap=cmap
                )

                ax = fig.axes[0]
                ax.set_axis_off()
                ax.set_title('')

                # 清理非法字符
                safe_mz = mz
                for char in ['(', ')', ':', ' ', '/', '\\', '<', '>', '"', '|', '?', '*']:
                    safe_mz = safe_mz.replace(char, '_')

                save_path = os.path.join(topic_dir, f"{safe_mz}.tiff")
                fig.savefig(save_path, dpi=600, format='tiff', bbox_inches='tight', pad_inches=0)
                plt.close(fig)

                print(f"    ✅ Saved: {save_path}")
            else:
                print(f"    ⚠️ Warning: {mz} not found in adata.var_names")