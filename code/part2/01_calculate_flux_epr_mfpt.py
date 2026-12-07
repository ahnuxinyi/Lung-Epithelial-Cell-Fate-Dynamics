# -*- coding: utf-8 -*-
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path

import anndata
import dynamo as dyn
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

from config_flux_epr_mfpt import (
    ACTION_BASE,
    ADATA_PATH,
    D_VALUES,
    LANDSCAPE_DIRS,
    LAP_INPUT,
    OUTER_LAYERS,
    OUTPUT_DIR,
    PATH_POINTS,
    PSS_RELATIVE_THRESHOLD,
    TRANSITION_IDS,
    VECTOR_FIELD_CHUNK_SIZE,
)


def read_csv_array(path):
    array = np.loadtxt(path, delimiter=",")
    if array.ndim != 2 or not np.all(np.isfinite(array)):
        raise ValueError(f"文件不是有限二维数组：{path}")
    return array


def choose_xy_columns(df):
    columns = {str(c).strip().lower(): c for c in df.columns}
    pairs = [
        ("x", "y"),
        ("umap1", "umap2"),
        ("umap_1", "umap_2"),
        ("path_x", "path_y"),
        ("lap_x", "lap_y"),
    ]
    for x_name, y_name in pairs:
        if x_name in columns and y_name in columns:
            return columns[x_name], columns[y_name]
    raise ValueError("路径文件必须包含 x、y 或 UMAP1、UMAP2 坐标列。")


def load_paths(path_input):
    path_input = Path(path_input)
    paths = {}

    if path_input.is_file():
        df = pd.read_csv(path_input)
        if "transition_id" not in df.columns:
            raise ValueError("合并路径文件必须包含 transition_id 列。")
        x_col, y_col = choose_xy_columns(df)
        for transition_id in TRANSITION_IDS:
            part = df.loc[df["transition_id"] == transition_id, [x_col, y_col]]
            xy = part.to_numpy(dtype=float)
            xy = xy[np.all(np.isfinite(xy), axis=1)]
            if len(xy) < 2:
                raise ValueError(f"路径点不足：{transition_id}")
            paths[transition_id] = xy
        return paths

    if path_input.is_dir():
        for transition_id in TRANSITION_IDS:
            path = path_input / f"{transition_id}_dense_path.csv"
            if not path.exists():
                raise FileNotFoundError(path)
            df = pd.read_csv(path)
            x_col, y_col = choose_xy_columns(df)
            xy = df[[x_col, y_col]].to_numpy(dtype=float)
            xy = xy[np.all(np.isfinite(xy), axis=1)]
            if len(xy) < 2:
                raise ValueError(f"路径点不足：{transition_id}")
            paths[transition_id] = xy
        return paths

    raise FileNotFoundError(f"找不到 LAP 输入：{path_input}")


def resample_path(path_xy, n_points=500):
    segment = np.diff(path_xy, axis=0)
    segment_length = np.linalg.norm(segment, axis=1)
    keep = np.r_[True, segment_length > 0]
    path_xy = path_xy[keep]

    segment = np.diff(path_xy, axis=0)
    segment_length = np.linalg.norm(segment, axis=1)
    arc = np.r_[0.0, np.cumsum(segment_length)]
    length = float(arc[-1])
    if length <= 0:
        raise ValueError("LAP 总长度必须大于 0。")

    dense_arc = np.linspace(0.0, length, n_points)
    dense_x = np.interp(dense_arc, arc, path_xy[:, 0])
    dense_y = np.interp(dense_arc, arc, path_xy[:, 1])
    dense_path = np.column_stack([dense_x, dense_y])

    tangent = np.gradient(dense_path, dense_arc, axis=0)
    tangent_norm = np.linalg.norm(tangent, axis=1)
    tangent = tangent / tangent_norm[:, None]

    return dense_path, dense_arc, tangent, length


def evaluate_vector_field(points, vecfld, chunk_size=5000):
    values = []
    for start in range(0, len(points), chunk_size):
        chunk = points[start:start + chunk_size]
        kernel = dyn.vf.utils.con_K(
            chunk,
            vecfld["X_ctrl"],
            vecfld["beta"],
        )
        if isinstance(kernel, tuple):
            kernel = kernel[0]
        values.append(np.asarray(kernel.dot(vecfld["C"]), dtype=float))
    values = np.vstack(values)
    if values.shape != (len(points), 2):
        raise ValueError(f"矢量场输出形状异常：{values.shape}")
    return values


def trapezoid(values, coordinates):
    if hasattr(np, "trapezoid"):
        return float(np.trapezoid(values, coordinates))
    return float(np.trapz(values, coordinates))


def calculate_path_flux(path_xy, xlin, ylin, jx, jy):
    dense_path, arc, tangent, length = resample_path(path_xy, PATH_POINTS)

    jx_fun = RegularGridInterpolator(
        (ylin, xlin), jx, bounds_error=True
    )
    jy_fun = RegularGridInterpolator(
        (ylin, xlin), jy, bounds_error=True
    )

    query = np.column_stack([dense_path[:, 1], dense_path[:, 0]])
    jx_path = jx_fun(query)
    jy_path = jy_fun(query)
    tangent_flux = jx_path * tangent[:, 0] + jy_path * tangent[:, 1]

    signed_flux = trapezoid(tangent_flux, arc) / length
    forward_flux = trapezoid(np.maximum(tangent_flux, 0.0), arc) / length
    absolute_flux = trapezoid(np.abs(tangent_flux), arc) / length

    samples = pd.DataFrame({
        "arc_length": arc,
        "x": dense_path[:, 0],
        "y": dense_path[:, 1],
        "tangent_x": tangent[:, 0],
        "tangent_y": tangent[:, 1],
        "Jx": jx_path,
        "Jy": jy_path,
        "J_dot_tangent": tangent_flux,
    })

    return signed_flux, forward_flux, absolute_flux, samples


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    field_dir = OUTPUT_DIR / "各D概率通量场"
    sample_dir = OUTPUT_DIR / "各D路径采样"
    field_dir.mkdir(exist_ok=True)
    sample_dir.mkdir(exist_ok=True)

    print("reading vector field:", ADATA_PATH)
    adata = anndata.read_h5ad(ADATA_PATH)
    if "VecFld_umap" not in adata.uns:
        raise KeyError("adata.uns['VecFld_umap'] 不存在。")
    vecfld = adata.uns["VecFld_umap"]

    paths = load_paths(LAP_INPUT)

    reference_xgrid = None
    reference_ygrid = None
    fx = None
    fy = None

    global_rows = []
    path_rows = []

    for D in D_VALUES:
        print("calculating D =", D)
        input_dir = LANDSCAPE_DIRS[D]

        xgrid = read_csv_array(input_dir / "Xgrid.csv")
        ygrid = read_csv_array(input_dir / "Ygrid.csv")
        p_smooth = read_csv_array(input_dir / "p_smooth.csv")

        if xgrid.shape != ygrid.shape or xgrid.shape != p_smooth.shape:
            raise ValueError(f"D={D} 的网格与概率形状不一致。")

        xlin = xgrid[0, :]
        ylin = ygrid[:, 0]
        dx = float(np.mean(np.diff(xlin)))
        dy = float(np.mean(np.diff(ylin)))
        dA = dx * dy

        if dx <= 0 or dy <= 0:
            raise ValueError("Xgrid、Ygrid 必须严格递增。")

        if reference_xgrid is None:
            reference_xgrid = xgrid.copy()
            reference_ygrid = ygrid.copy()

            points = np.column_stack([xgrid.ravel(), ygrid.ravel()])
            force = evaluate_vector_field(
                points,
                vecfld,
                VECTOR_FIELD_CHUNK_SIZE,
            )
            fx = force[:, 0].reshape(xgrid.shape)
            fy = force[:, 1].reshape(ygrid.shape)

            np.savetxt(OUTPUT_DIR / "Fx.csv", fx, delimiter=",")
            np.savetxt(OUTPUT_DIR / "Fy.csv", fy, delimiter=",")
        else:
            if not np.allclose(xgrid, reference_xgrid):
                raise ValueError(f"D={D} 的 Xgrid 与参考网格不一致。")
            if not np.allclose(ygrid, reference_ygrid):
                raise ValueError(f"D={D} 的 Ygrid 与参考网格不一致。")

        # p_smooth 是离散概率质量；概率通量公式使用概率密度。
        p_mass = p_smooth / np.sum(p_smooth)
        pss = p_mass / dA

        dp_dy, dp_dx = np.gradient(pss, dy, dx, edge_order=2)
        jx = fx * pss - D * dp_dx
        jy = fy * pss - D * dp_dy
        flux_magnitude = np.sqrt(jx ** 2 + jy ** 2)

        interior = np.zeros_like(pss, dtype=bool)
        interior[
            OUTER_LAYERS:-OUTER_LAYERS,
            OUTER_LAYERS:-OUTER_LAYERS,
        ] = True

        probability_mask = pss > PSS_RELATIVE_THRESHOLD * np.nanmax(pss)
        finite_mask = (
            np.isfinite(pss)
            & np.isfinite(fx)
            & np.isfinite(fy)
            & np.isfinite(jx)
            & np.isfinite(jy)
        )
        valid = interior & probability_mask & finite_mask

        j_square = jx ** 2 + jy ** 2
        epr_paper = float(np.sum(j_square[valid] / pss[valid]) * dA)
        epr_standard = epr_paper / D
        hdr = float(np.sum((fx * jx + fy * jy)[valid]) * dA)
        epr_hdr_difference = abs(epr_paper - hdr) / max(
            abs(epr_paper), abs(hdr), 1e-300
        )

        global_flux_full = float(np.sum(flux_magnitude[finite_mask]) * dA)
        global_flux_interior = float(np.sum(flux_magnitude[interior & finite_mask]) * dA)
        retained_probability_mass = float(np.sum(pss[interior]) * dA)
        normalization_error = abs(float(np.sum(pss) * dA) - 1.0)

        if epr_hdr_difference <= 0.10:
            qa_status = "PASS"
        elif epr_hdr_difference <= 0.20:
            qa_status = "WARNING"
        else:
            qa_status = "FAIL"

        global_rows.append({
            "D": D,
            "dx": dx,
            "dy": dy,
            "retained_probability_mass": retained_probability_mass,
            "global_flux_full": global_flux_full,
            "global_flux_interior": global_flux_interior,
            "EPR_paper_interior": epr_paper,
            "EPR_standard_interior": epr_standard,
            "HDR_interior": hdr,
            "EPR_HDR_relative_difference": epr_hdr_difference,
            "probability_normalization_error": normalization_error,
            "EPR_QA_status": qa_status,
        })

        d_name = str(D).replace(".", "p")
        np.savez_compressed(
            field_dir / f"D{d_name}_flux_fields.npz",
            Pss_density=pss,
            Jx=jx,
            Jy=jy,
            flux_magnitude=flux_magnitude,
            valid_mask=valid,
        )

        for transition_id in TRANSITION_IDS:
            signed_flux, forward_flux, absolute_flux, samples = calculate_path_flux(
                paths[transition_id], xlin, ylin, jx, jy
            )

            action_base = ACTION_BASE[transition_id]
            action_D = action_base / D
            log_relative_mfpt = action_D
            relative_mfpt = float(np.exp(action_D))

            path_rows.append({
                "D": D,
                "transition_id": transition_id,
                "path_flux_signed": signed_flux,
                "path_flux_forward": forward_flux,
                "path_flux_absolute": absolute_flux,
                "action_base": action_base,
                "action_D": action_D,
                "log_relative_MFPT": log_relative_mfpt,
                "relative_MFPT": relative_mfpt,
                "EPR_paper_interior": epr_paper,
                "EPR_standard_interior": epr_standard,
                "HDR_interior": hdr,
                "EPR_QA_status": qa_status,
            })

            samples.insert(0, "transition_id", transition_id)
            samples.insert(0, "D", D)
            samples.to_csv(
                sample_dir / f"D{d_name}_{transition_id}_path_samples.csv",
                index=False,
                encoding="utf-8-sig",
            )

    global_df = pd.DataFrame(global_rows).sort_values("D")
    path_df = pd.DataFrame(path_rows).sort_values(["transition_id", "D"])

    global_df.to_csv(
        OUTPUT_DIR / "all_D_global_metrics.csv",
        index=False,
        encoding="utf-8-sig",
    )
    path_df.to_csv(
        OUTPUT_DIR / "all_D_six_paths_metrics.csv",
        index=False,
        encoding="utf-8-sig",
    )

    pd.DataFrame([
        {"transition_id": key, "action_base": value}
        for key, value in ACTION_BASE.items()
    ]).to_csv(
        OUTPUT_DIR / "action_base_used.csv",
        index=False,
        encoding="utf-8-sig",
    )

    print("global rows:", len(global_df))
    print("path rows:", len(path_df))
    print("results saved to:", OUTPUT_DIR)


if __name__ == "__main__":
    main()
