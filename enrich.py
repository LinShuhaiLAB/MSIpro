import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from gseapy import ssgsea


def run_enrichment(met_list,
                   met_sets,
                   selected_pathways=None,  # 新增：选择特定通路
                   background=None,
                   outdir=None,
                   plot_title="Enrichment",
                   figsize=(3, 6),
                   xtick_rot=45,
                   show_ring=True,
                   marker='o',
                   verbose=True,
                   save_format='svg'):
    """
    支持选择特定通路的富集分析
    """
    # Run enrichment analysis
    enr = gp.enrichr(gene_list=met_list,
                     gene_sets=met_sets,
                     background=background,
                     outdir=outdir,
                     verbose=verbose)

    # If results are empty, return
    if enr.results.shape[0] == 0:
        print("No significant enrichment found.")
        return enr, None

    # 如果指定了选择的通路，进行筛选
    if selected_pathways:
        filtered_results = enr.results[enr.results['Term'].isin(selected_pathways)]
        if filtered_results.empty:
            print("No selected pathways found in results. Showing all results.")
            filtered_results = enr.results
    else:
        filtered_results = enr.results

    # Create dotplot
    fig, ax = plt.subplots(figsize=figsize)
    gp.dotplot(filtered_results,
               column="Adjusted P-value",
               x='Gene_set',
               size=10,
               title=plot_title,
               xticklabels_rot=xtick_rot,
               show_ring=show_ring,
               marker=marker,
               ax=ax)
    # 隐藏横坐标
    ax.set_xticklabels([])  # 隐藏刻度标签
    ax.set_xlabel('')  # 隐藏 x 轴标签

    # 保存
    if outdir:
        import os
        os.makedirs(outdir, exist_ok=True)
        if selected_pathways:
            plot_path = os.path.join(outdir, f"selected_pathways.{save_format}")
        else:
            plot_path = os.path.join(outdir, f"enrichment_plot.{save_format}")
        plt.savefig(plot_path, format=save_format, bbox_inches='tight', dpi=300)
        print(f"Plot saved to: {plot_path}")

    plt.tight_layout()

    return enr, ax


import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from gseapy import ssgsea
import gseapy as gp


def plot_pathway_gsva(adata, met_sets, pathway, x_key='relative_x', y_key='relative_y',
                      outpath=None, cmap='RdYlBu_r', scale=True, min_size=1, max_size=1000,
                      score_type='nes'):
    """
    对质谱成像的 AnnData 绘制指定通路的空间 ssGSEA 热图。
    使用 KEGG_ID 作为基因/代谢物标识。
    """

    if pathway not in met_sets:
        raise ValueError(f"{pathway} not in met_sets!")

    # -------------------------
    # 构建表达矩阵，使用 KEGG_ID
    # -------------------------
    if 'KEGG_ID' not in adata.var.columns:
        raise ValueError("adata.var must contain 'KEGG_ID' column")

    expr = pd.DataFrame(
        adata.X.T,
        index=adata.var['KEGG_ID'].astype(str),
        columns=adata.obs_names
    )

    # 去掉 NA
    expr = expr[~expr.index.isin(['NA', 'nan', None])]
    # 对重复 KEGG_ID 求平均
    expr = expr.groupby(expr.index).mean()

    # -------------------------
    # 检查交集
    # -------------------------
    pathway_genes = [g for g in met_sets[pathway] if g in expr.index]
    if len(pathway_genes) == 0:
        raise ValueError(f"No overlap between pathway '{pathway}' and expression matrix KEGG_ID!")
    print(f"Pathway '{pathway}' overlap with expression matrix: {len(pathway_genes)} metabolites")

    # -------------------------
    # 计算 ssGSEA
    # -------------------------
    ssgsea_obj = ssgsea(
        data=expr,
        gene_sets={pathway: pathway_genes},
        sample_norm_method='rank',
        outdir=None,
        scale=scale,
        permutation_num=0,
        min_size=min_size,
        max_size=max_size,
        no_plot=True
    )

    # -------------------------
    # 处理 ssGSEA 结果 - 关键修复！
    # -------------------------
    if hasattr(ssgsea_obj, 'resultsOnSamples'):
        scores_df = ssgsea_obj.resultsOnSamples.copy()
    elif hasattr(ssgsea_obj, 'results'):
        results_dict = ssgsea_obj.results
        data_dict = {}
        for spot, pathways in results_dict.items():
            data_dict[spot] = {p: pathways[p][score_type] for p in pathways}
        scores_df = pd.DataFrame.from_dict(data_dict, orient='index')
    else:
        raise ValueError("无法解析 ssgsea 返回值")

    # -------------------------
    # 关键修复：确保顺序一致
    # -------------------------
    # 创建一个新的DataFrame，确保顺序与adata.obs完全一致
    scores_final = pd.DataFrame(index=adata.obs_names)
    scores_final[pathway] = scores_df.loc[adata.obs_names, pathway]  # 按正确顺序获取分数

    # 添加坐标信息
    scores_final['x'] = adata.obs[x_key].values
    scores_final['y'] = adata.obs[y_key].values
    scores_final['spot'] = adata.obs_names

    print("前5个spot的对应关系:")
    print(scores_final[['spot', pathway, 'x', 'y']].head())

    # -------------------------
    # 绘制空间热图
    # -------------------------
    df = scores_final[['x', 'y', pathway]].copy()
    df.rename(columns={pathway: 'score'}, inplace=True)

    # 创建透视表
    pivot_table = df.pivot(index='y', columns='x', values='score')
    pivot_table = pivot_table.sort_index(ascending=False)

    # plt.figure(figsize=(10, 8))
    # sns.heatmap(pivot_table, cmap=cmap, cbar_kws={'label': f'ssGSEA {score_type}'}, square=True)
    # plt.title(f'{pathway} Pathway Activity', fontsize=14, fontweight='bold')
    # plt.xlabel('X Coordinate')
    # plt.ylabel('Y Coordinate')
    # plt.tight_layout()

    # if outpath:
    #     plt.savefig(outpath, dpi=300, bbox_inches='tight')
    #     plt.close()
    #     print(f"Plot saved to {outpath}")
    # else:
    #     plt.show()

    plt.figure(figsize=(10, 8))
    sns.heatmap(pivot_table, cmap=cmap, cbar_kws={'label': f'ssGSEA {score_type}'}, square=True,
                xticklabels=False, yticklabels=False)  # 去掉坐标轴刻度标签

    plt.title(f'{pathway} Pathway Activity', fontsize=14, fontweight='bold')

    # 去掉坐标轴标签
    plt.xlabel('')
    plt.ylabel('')

    # 去掉坐标轴线
    plt.gca().spines['top'].set_visible(False)
    plt.gca().spines['right'].set_visible(False)
    plt.gca().spines['bottom'].set_visible(False)
    plt.gca().spines['left'].set_visible(False)

    # 去掉坐标轴刻度
    plt.tick_params(left=False, bottom=False)

    plt.tight_layout()

    if outpath:
        plt.savefig(outpath, dpi=600, bbox_inches='tight', format='tiff')
        plt.close()
        print(f"Plot saved to {outpath}")
    else:
        plt.show()

    return scores_final


def read_gmt_pandas_simple(gmt_path):
    """
    使用Pandas读取GMT文件，返回一个字典。
    键：基因集名称
    值：基因列表
    """
    gmt_dict = {}
    with open(gmt_path, 'r') as file:
        for line in file:
            parts = line.strip().split('\t')
            met_set_name = parts[0]   # 通路名
            mets = parts[1:]           # 从第二列开始都是基因
            gmt_dict[met_set_name] = mets
    return gmt_dict