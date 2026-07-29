import pandas as pd
import csv
import anndata as ad
import numpy as np
import scanpy as sc
import re


def ms_to_anndata(ms_file, spot_file, chunk_size=10000, resolution=20, save_path=None):
    """
    将 MSI 原始 csv（含 m/z）和 spot 坐标 csv 文件整合成 AnnData 对象。
    参数
    ----------
    ms_file : str
        MSI 数据文件路径（如 05.csv）
    spot_file : str
        Spot 坐标文件路径（如 05-spot.csv）
    chunk_size : int
        分块读取大小，默认 10000 行
    resolution : float
        空间分辨率（单位 µm）。默认 20 µm。
        用于计算 relative_x / relative_y。
    save_path : str or None
        若提供，则保存为 .h5ad
    返回
    ----------
    adata : AnnData
    """
    print("▶ 读取 MSI 数据...")
    data_chunks = []
    header = None
    start_data = False

    with open(ms_file, 'r', encoding='utf-8') as f:
        reader = csv.reader(f, delimiter=';')
        chunk = []

        for row in reader:
            if row and row[0].startswith("m/z"):
                start_data = True
                header = row
                continue

            if start_data:
                if len(row) < len(header):
                    if chunk:
                        chunk[-1].extend(row)
                    else:
                        chunk.append(row)
                else:
                    chunk.append(row)

                if len(chunk) >= chunk_size:
                    df_chunk = pd.DataFrame(chunk, columns=header)
                    for col in df_chunk.columns[1:]:
                        df_chunk[col] = pd.to_numeric(df_chunk[col], errors='coerce')
                    data_chunks.append(df_chunk)
                    chunk = []

        if chunk:
            df_chunk = pd.DataFrame(chunk, columns=header)
            for col in df_chunk.columns[1:]:
                df_chunk[col] = pd.to_numeric(df_chunk[col], errors='coerce')
            data_chunks.append(df_chunk)

    df_ms = pd.concat(data_chunks, ignore_index=True)

    print("▶ 转置 MSI 数据矩阵...")
    df_ms_t = df_ms.set_index('m/z').T

    print("▶ 读取 spot 坐标文件...")
    with open(spot_file, 'r') as f:
        reader = csv.reader(f, delimiter=';')
        for row in reader:
            if row and row[0].startswith("Spot"):
                header = row
                break
        
        data = []
        for row in reader:
            data.append(row)

    df_spot = pd.DataFrame(data, columns=header)

    # 转换坐标类型
    df_spot['x'] = df_spot['x'].astype(float).round(2)
    df_spot['y'] = df_spot['y'].astype(float).round(2)

    # 计算相对坐标
    min_x = df_spot['x'].min()
    min_y = df_spot['y'].min()

    print(f"▶ 使用分辨率 resolution = {resolution} µm 计算相对坐标...")

    df_spot['relative_x'] = (df_spot['x'] - min_x) / resolution
    df_spot['relative_y'] = (df_spot['y'] - min_y) / resolution

    print("▶ 构建 AnnData...")

    X_data = df_ms_t.values
    obs_data = df_spot[['relative_x', 'relative_y']]
    var_data = pd.DataFrame(df_ms_t.columns, index=df_ms_t.columns, columns=['m/z'])

    adata = ad.AnnData(
        X=X_data,
        obs=obs_data,
        var=var_data,
        obsm={'spatial': obs_data.values}
    )

    print(adata)

    if save_path:
        print(f"▶ 保存 AnnData 到：{save_path}")
        adata.write(save_path)

    print("✅ 完成！")
    return adata



def build_theoretical_mz_database(
        metabolite_df,
        adduct_list=None
):
    """
    根据代谢物名称和分子式生成理论m/z数据库
    Parameters
    ----------
    metabolite_df : pd.DataFrame
        必须包含:
        Name
        Formula
        指定生成哪些加和形式
        可选:
        [M+H]+
        [M+Na]+
        [M+K]+
        [M+NH4]+
        [M-H]-
        [M+Cl]- 默认全部生成
    Returns
    -------
    Database : pd.DataFrame
        可以直接输入 annotate_mz()
    """
    # ===============================
    # 元素精确质量
    # ===============================
    element_mass = {
        "C":12.000000,
        "H":1.007825,
        "N":14.003074,
        "O":15.994915,
        "P":30.973762,
        "S":31.972071,
        "F":18.998403,
        "Cl":34.968853,
        "Br":78.918338
    }
    # ===============================
    # 常见加和形式
    # mass 是相对于neutral molecule
    # ===============================
    adducts = {
        "[M+H]+":
            1.007276,
        "[M+Na]+":
            22.989218,
        "[M+K]+":
            38.963158,
        "[M+NH4]+":
            18.033823,
        "[M-H]-":
            -1.007276,
        "[M+Cl]-":
            34.969402
    }
    if adduct_list is None:
        adduct_list=list(adducts.keys())
    # 检查输入
    for a in adduct_list:
        if a not in adducts:
            raise ValueError(
                f"Unknown adduct {a}"
            )
    # ===============================
    # 分子式计算
    # ===============================
    def formula_mass(formula):
        atoms = re.findall(
            r"([A-Z][a-z]*)(\d*)",
            formula
        )
        mass=0
        for atom,num in atoms:
            if num=="":
                num=1
            else:
                num=int(num)
            if atom not in element_mass:
                raise ValueError(
                    f"Element {atom} not supported"
                )
            mass += (
                element_mass[atom]
                *
                num
            )
        return mass
    # ===============================
    # 生成数据库
    # ===============================
    results=[]
    for _,row in metabolite_df.iterrows():
        name=row["Name"]
        formula=row["Formula"]
        neutral=formula_mass(
            formula
        )
        record={
            "Name":name,
            "Formula":formula,
            # 为兼容annotate_mz
            "info1":"",
            "info2":""
        }
        for adduct in adduct_list:
            record[adduct]=round(
                neutral + adducts[adduct],
                6
            )
        results.append(record)
    Database=pd.DataFrame(results)
    return Database


def annotate_mz(MSIdata, Database, ppm_threshold=20, output_file=None):
    """
    根据理论 m/z 数据库对 MSI 数据进行注释。

    Parameters
    ----------
    MSIdata : pd.DataFrame
        包含实际测得的 m/z 值的 DataFrame，第一列为 m/z。
    Database : pd.DataFrame
        代谢物数据库，第一列为代谢物名称，第5列及以后为理论 m/z（不同加和形式）。
    ppm_threshold : float
        ppm 容差，默认 20 ppm。
    output_file : str or None
        如果提供路径，则将结果保存为 CSV。

    Returns
    -------
    Annotator : pd.DataFrame
        注释结果，包含每个 m/z 对应的候选代谢物、所有 ppm 值及最优匹配。
    """

    r1, c1 = MSIdata.shape
    r2, c2 = Database.shape

    # 创建 Annotator 矩阵
    Annotator = pd.DataFrame(np.full((r1, c2 - 1,), "", dtype=object))
    Annotator.iloc[:, 0] = MSIdata.iloc[:, 0]
    Annotator.columns = ['m/z'] + list(Database.columns[4:]) + ['ppm_values', 'result']

    for i in range(r1):
        mea = float(MSIdata.iloc[i, 0])
        all_candidates = []
        all_ppm_values = []
        min_ppm = float('inf')
        best_match = ""

        for a in range(4, c2):
            local_candidates = []
            for j in range(r2):
                try:
                    theor = float(Database.iloc[j, a])
                except:
                    continue
                ppm = abs(theor - mea) / theor * 1e6
                if ppm < ppm_threshold:
                    metabolite = Database.iloc[j, 0]
                    candidate_str = f"{metabolite}({ppm:.2f} ppm)"
                    local_candidates.append(candidate_str)
                    all_candidates.append(candidate_str)
                    all_ppm_values.append(ppm)
                    if ppm < min_ppm:
                        min_ppm = ppm
                        best_match = metabolite
            Annotator.iloc[i, a - 3] = "; ".join(local_candidates)

        Annotator.iloc[i, -2] = ", ".join([f"{v:.2f}" for v in all_ppm_values])
        Annotator.iloc[i, -1] = best_match

    if output_file:
        Annotator.to_csv(output_file, index=False)
        print(f"Annotation saved to {output_file}")

    return Annotator


def normalize_adata(adata, method='TIC', layer=None, inplace=True):
    """
    对 AnnData 对象进行归一化，并备份原始 X 为 X_raw
    Parameters
    ----------
    adata : AnnData
        待归一化的 AnnData 对象
    method : str
        归一化方法，'TIC' 或 'RMS'
        - TIC: 每个spot总强度归一化（Total Ion Current）
        - RMS: 每个spot平方和开根号归一化（Root Mean Square）
    layer : str or None
        如果指定，则对 layer 进行归一化；否则对 adata.X
    inplace : bool
        是否在原对象上修改
    Returns
    -------
    adata : AnnData
        归一化后的 AnnData 对象（如果 inplace=True 则修改原对象）
    """
    if not inplace:
        adata = adata.copy()
    
    # 备份原始数据
    if layer is None and 'X_raw' not in adata.uns:
        adata.uns['X_raw'] = adata.X.copy()
    elif layer is not None and f'{layer}_raw' not in adata.uns:
        adata.uns[f'{layer}_raw'] = adata.layers[layer].copy()
    
    X = adata.X if layer is None else adata.layers[layer]
    
    if method.upper() == 'TIC':
        # 每行除以总强度
        row_sums = X.sum(axis=1)
        row_sums[row_sums == 0] = 1  # 避免除0
        X_norm = X / row_sums[:, None]
    
    elif method.upper() == 'RMS':
        # 每行除以平方和开根号
        rms = np.sqrt((X**2).sum(axis=1))
        rms[rms == 0] = 1
        X_norm = X / rms[:, None]
    
    else:
        raise ValueError("method should be 'TIC' or 'RMS'")
    
    # 更新 adata
    if layer is None:
        adata.X = X_norm
    else:
        adata.layers[layer] = X_norm
    
    return adata
