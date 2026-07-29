import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import openpyxl
from matplotlib_venn import venn3
import matplotlib.pyplot as plt
import os
import scanpy as sc
import numpy as np
import seaborn as sns


colors = [
    "#00008B",  # 深蓝
    "#0000FF",  # 蓝
    "#00FFFF",  # 青
    "#00FF00",  # 绿
    "#FFFF00",  # 黄
    "#FFA500",  # 橙
    "#FF0000"   # 红
]

cmap = sns.blend_palette(colors, as_cmap=True)



def diff_metabolites_excel(file_path, group1_sheets, group2_sheets,
                           exclude_cols=None, FC_cutoff=np.log2(1.2),
                           P_cutoff=0.05, save_path="diff_results.xlsx"):
    """
    差异分析 + 计算 CK/HH 两组平均值
    """
    if exclude_cols is None:
        exclude_cols = ["Others",]

    all_sheets = pd.read_excel(file_path, sheet_name=None)

    def process_sheet(sheet_name):
        df = all_sheets[sheet_name].copy()
        df = df.drop(columns=[c for c in exclude_cols if c in df.columns], errors='ignore')
        df.set_index(df.columns[0], inplace=True)
        return df

    group1_list = [process_sheet(s) for s in group1_sheets]  # CK
    group2_list = [process_sheet(s) for s in group2_sheets]  # HH

    def split_by_region(sample_list):
        regions = sample_list[0].columns
        region_data = {}
        for region in regions:
            combined = pd.concat([df[region] for df in sample_list], axis=1)
            combined.columns = [f"{i+1}" for i in range(len(sample_list))]
            region_data[region] = combined
        return region_data

    group1_regions = split_by_region(group1_list)
    group2_regions = split_by_region(group2_list)

    all_results = {}
    region_names = set(group1_regions.keys()) & set(group2_regions.keys())

    for region in region_names:
        df1 = group1_regions[region]  # CK
        df2 = group2_regions[region]  # HH

        common_mets = df1.index.intersection(df2.index)
        results = pd.DataFrame(index=common_mets)
        results["Metabolite"] = common_mets

        # 计算均值
        results["Group1_mean"] = df1.mean(axis=1)  # CK
        results["Group2_mean"] = df2.mean(axis=1)  # HH

        results["log2FC"] = np.log2(results["Group2_mean"] / results["Group1_mean"])
        results["PValue"] = np.nan

        # 计算 t 检验
        for met in common_mets:
            x = df1.loc[met].astype(float).values
            y = df2.loc[met].astype(float).values

            if len(x) < 2 or len(y) < 2 or np.all(x == x[0]) or np.all(y == y[0]):
                continue

            ttest = ttest_ind(y, x, equal_var=False)
            results.loc[met, "PValue"] = ttest.pvalue

        # FDR
        mask = results["PValue"].notna()
        results.loc[mask, "FDR"] = multipletests(results.loc[mask, "PValue"], method="fdr_bh")[1]

        # 标记 Up/Down
        results["change"] = "Non"
        results.loc[(results["log2FC"] > FC_cutoff) & (results["PValue"] < P_cutoff), "change"] = "Up"
        results.loc[(results["log2FC"] < -FC_cutoff) & (results["PValue"] < P_cutoff), "change"] = "Down"

        results["Region"] = region
        all_results[region] = results

    # 输出 Excel
    with pd.ExcelWriter(save_path, engine='openpyxl') as writer:
        for region, df in all_results.items():
            safe_name = "".join([c if c.isalnum() else "_" for c in region])[:31]
            df.to_excel(writer, sheet_name=safe_name, index=False)

    print(f"差异代谢物分析完成，结果已保存到 {save_path}")
    return all_results



def plot_venn_diff(diff_results, regions, colors, change_type="Up", save_path=None, figsize=(8,6)):
    """
    绘制三区域代谢物的 Venn 图，并可保存为 SVG
    
    Parameters
    ----------
    diff_results : dict
        差异分析结果字典，key 为区域名，value 为 DataFrame
    regions : list of str
        三个区域的名称
    colors : list of str
        对应三个区域的颜色
    change_type : str
        "Up" 或 "Down"，选择绘制哪类代谢物
    save_path : str or None
        保存路径，支持 .svg、.png 等格式，如果为 None 则只显示
    figsize : tuple
        图像大小
    """
    # 提取集合
    sets = []
    for region in regions:
        df = diff_results[region]
        met_set = set(df.loc[df['change'] == change_type, 'Metabolite'])
        sets.append(met_set)
    
    # 计算 Venn3 子集大小
    subsets = (
        len(sets[0] - sets[1] - sets[2]),       
        len(sets[1] - sets[0] - sets[2]),       
        len((sets[0] & sets[1]) - sets[2]),     
        len(sets[2] - sets[0] - sets[1]),       
        len((sets[0] & sets[2]) - sets[1]),     
        len((sets[1] & sets[2]) - sets[0]),     
        len(sets[0] & sets[1] & sets[2])        
    )
    
    # 绘图
    plt.figure(figsize=figsize)
    v = venn3(subsets=subsets, set_labels=regions, set_colors=colors, alpha=0.5)
    plt.title(f"{change_type} Metabolites", fontsize=14)
    
    # 保存或显示
    if save_path:
        plt.savefig(save_path, format=save_path.split('.')[-1], dpi=300, bbox_inches='tight')
    plt.show()
    return v


def plot_volcano(df, FC_cutoff=np.log2(1.2), P_cutoff=0.05, title=None, save_path=None):
    """
    df: 差异分析结果 DataFrame, 包含 log2FC, PValue, change
    """
    if title is None:
        title = df['Region'].iloc[0] if 'Region' in df.columns else 'Volcano'

    # 横轴 log2FC, 纵轴 -log10(PValue)
    df_plot = df.copy()
    df_plot['neglog10P'] = -np.log10(df_plot['PValue'])
    
    colors = df_plot['change'].map({'Up':'red', 'Down':'blue', 'Non':'gray'}).fillna('gray')

    plt.figure(figsize=(6,6))
    plt.scatter(df_plot['log2FC'], df_plot['neglog10P'], c=colors, alpha=0.7, s=20)
    
    # 绘制阈值线
    plt.axhline(-np.log10(P_cutoff), color='black', linestyle='--', linewidth=1)
    plt.axvline(FC_cutoff, color='black', linestyle='--', linewidth=1)
    plt.axvline(-FC_cutoff, color='black', linestyle='--', linewidth=1)
    
    plt.xlabel('log2 Fold Change')
    plt.ylabel('-log10(P-value)')
    plt.title(title)
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=600)
        print(f"Volcano plot saved: {save_path}")
    
    plt.show()




def plot_DEM_violin(
    adata,
    metabolites,
    cluster_key,
    cluster1,
    cluster2,
    dem_result=None,
    p_type="FDR",
    log_transform=True,
    facet=False,
    figsize=(6,4)
):

    groups = [
        str(cluster1),
        str(cluster2)
    ]
    cluster_values = (
        adata.obs[cluster_key]
        .astype(str)
    )
    data=[]
    for mz in metabolites:
        values = adata[:, mz].X
        if hasattr(values,"toarray"):
            values = values.toarray().flatten()
        else:
            values=np.array(values).flatten()
        if log_transform:
            values=np.log1p(values)
        tmp=pd.DataFrame({

            "Intensity":values,
            "Cluster":cluster_values.values,
            "Metabolite":str(mz)

        })
        tmp=tmp[
            tmp["Cluster"].isin(groups)
        ]
        data.append(tmp)
    plot_df=pd.concat(data)
    # ==================================================
    # 1. 普通模式
    # ==================================================
    if not facet:
        fig,ax=plt.subplots(
            figsize=figsize
        )
        sns.violinplot(
            data=plot_df,
            x="Metabolite",
            y="Intensity",
            hue="Cluster",
            cut=0,
            ax=ax
        )
        # p value / significance
        if dem_result is not None:
            ymax=plot_df["Intensity"].max()
            for i,mz in enumerate(metabolites):

                row=dem_result[
                    dem_result["mz"].astype(str)
                    ==
                    str(mz)
                ]
                if len(row)>0:
                    p=row.iloc[0][p_type]
                    if p<0.001:
                        label="***"
                    elif p<0.01:
                        label="**"
                    elif p<0.05:
                        label="*"
                    else:
                        label="ns"
                    ax.text(
                        i,
                        ymax*1.05,
                        label,
                        ha="center"
                    )
        ax.legend(
            title="Cluster",
            bbox_to_anchor=(1.05,1),
            loc="upper left"
        )
        plt.xticks(rotation=45)
        plt.tight_layout()
        plt.show()

    # ==================================================
    # 2. facet 分面模式
    # ==================================================
    else:
        g=sns.FacetGrid(
            plot_df,
            col="Metabolite",
            hue="Cluster",
            col_wrap=3,
            sharey=False,
            height=figsize[1]
        )
        g.map_dataframe(
            sns.violinplot,
            x="Cluster",
            y="Intensity",
            cut=0,
            order=groups
        )
        g.add_legend(
            title="Cluster"
        )

        # 添加p值
        if dem_result is not None:
            for ax,mz in zip(
                g.axes.flat,
                metabolites
            ):
                row=dem_result[
                    dem_result["mz"].astype(str)
                    ==
                    str(mz)
                ]

                if len(row)>0:

                    p=row.iloc[0][p_type]
                    if p<0.001:
                        label="***"
                    elif p<0.01:
                        label="**"
                    elif p<0.05:
                        label="*"
                    else:
                        label="ns"
                    ax.text(
                        0.5,
                        0.95,
                        label,
                        transform=ax.transAxes,
                        ha="center"
                    )
        g.set_axis_labels(
            "",
            "log1p(Intensity)"
            if log_transform
            else "Intensity"
        )
        plt.tight_layout()
        plt.show()

# 定义一个函数保存每个 plot 为 TIFF 格式
def save_multisample_spatialplots(datasets, colors, save_dir, vmax_percentile=99, cmap=cmap):
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # 为每个离子计算99%的vmax
    color_vmax = {}  # 存储每个离子的 vmax 值（99%的百分位）
    for color in colors:
        vmax_value = -np.inf
        for adata in datasets:
            if color in adata.var_names:
                color_idx = adata.var_names.get_loc(color)
                # 获取该列的99百分位值作为 vmax
                vmax_value = max(vmax_value, np.percentile(adata.X[:, color_idx], vmax_percentile))  # 计算99百分位
        color_vmax[color] = vmax_value  # 保存该离子的 vmax（99%）

    # 循环每个数据集
    for idx, adata in enumerate(datasets):
        # 为每个 adata 创建一个单独的目录
        adata_dir = os.path.join(save_dir, f"adata{idx + 1}")
        os.makedirs(adata_dir, exist_ok=True)

        # 循环每个颜色离子
        for color in colors:
            if color in adata.var_names:
                # 使用 scanpy 的 spatial 可视化，返回 fig 对象，去掉图例和 colorbar
                fig = sc.pl.spatial(
                    adata,
                    color=color,
                    spot_size=1,
                    show=False,
                    return_fig=True,
                    legend_loc=None,
                    colorbar_loc=None,
                    vmax=color_vmax[color],
                    cmap=cmap
                )

                # 获取图形的轴
                ax = fig.axes[0]
                ax.set_axis_off()
                ax.set_title('')  # 去除标题

                # 处理非法字符
                illegal_chars = ['(', ')', ':', ' ', '/', '\\', '<', '>', '"', '|', '?', '*']
                safe_color = color
                for char in illegal_chars:
                    safe_color = safe_color.replace(char, '_')

                # 保存图像
                save_path = os.path.join(adata_dir, f"{safe_color}.tiff")
                fig.savefig(save_path, dpi=600, format='tiff',
                            bbox_inches='tight', pad_inches=0)  # 去除边框
                plt.close(fig)  # 避免内存泄漏
                print(f"Saved: {save_path}")
            else:
                print(f"Warning: {color} not found in adata.var_names!")


def plot_spatial_ions(
        adata,
        ions,
        layer=None,
        spot_size=1,
        vmax_percentile=99,
        cmap="viridis",
        save_path=None,
        save_dpi=600,
        show=True,
        colorbar=True
):
    # 统一处理 ions 为 list
    if isinstance(ions, str):
        ions = [ions]

    # 选择数据层
    X = adata.X if layer is None else adata.layers[layer]

    for ion in ions:
        if ion not in adata.var_names:
            print(f"[Warning] Ion '{ion}' not found in var_names; skipped.")
            continue

        ion_idx = adata.var_names.get_loc(ion)
        vmax = np.percentile(X[:, ion_idx], vmax_percentile)

        fig = sc.pl.spatial(
            adata,
            color=ion,
            spot_size=spot_size,
            cmap=cmap,
            vmax=vmax,
            show=False,
            return_fig=True,
            legend_loc=None,
            colorbar_loc="right" if colorbar else None
        )

        ax = fig.axes[0]
        ax.set_axis_off()
        ax.set_title("")

        if save_path:
            # 安全命名
            safe_name = ion.translate(str.maketrans({c: "_" for c in "(): /\\<>\"|?*"}))
            full_path = os.path.join(save_path, f"{safe_name}.tiff")
            os.makedirs(save_path, exist_ok=True)
            fig.savefig(full_path, dpi=save_dpi, format="tiff", bbox_inches="tight", pad_inches=0)
            print(f"[Saved] {full_path}")

        if show:
            plt.show(fig)
        plt.close(fig)