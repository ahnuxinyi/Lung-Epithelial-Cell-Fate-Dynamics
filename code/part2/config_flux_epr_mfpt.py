# -*- coding: utf-8 -*-
from pathlib import Path

# ============================================================
# 只需要检查这里的路径
# ============================================================
PROJECT_ROOT = Path(r"E:/term2/ultimate/Flux_EPR_MFPT_code")

ADATA_PATH = "E:/term2/ultimate/data/step1_velo_vfield_New.h5ad"

LANDSCAPE_DIRS = {
    0.22: PROJECT_ROOT /  "landscape_input" / "New_final_0.22",
    0.24: PROJECT_ROOT /  "landscape_input" / "New_final_0.24",
    0.26: PROJECT_ROOT /  "landscape_input" / "New_final_0.26",
    0.30: PROJECT_ROOT /  "landscape_input" / "New_final_0.3",
    0.35: PROJECT_ROOT /  "landscape_input" / "New_final_0.35",
    0.40: PROJECT_ROOT /  "landscape_input" / "New_final_0.4",
}

# 可以填写一个合并路径文件，也可以填写包含六个 *_dense_path.csv 的文件夹。
# 合并文件至少包含 transition_id、x、y 三列。
LAP_INPUT = (
    PROJECT_ROOT
    / "LAP_input"
    / "canonical_six_paths_500.csv"
)

OUTPUT_DIR = (
    PROJECT_ROOT
    / "Flux_EPR_MFPT_最终计算"
)

# ============================================================
# 固定计算参数
# ============================================================
D_VALUES = [0.22, 0.24, 0.26, 0.30, 0.35, 0.40]
PATH_POINTS = 500
OUTER_LAYERS = 2
PSS_RELATIVE_THRESHOLD = 1e-8
VECTOR_FIELD_CHUNK_SIZE = 5000

TRANSITION_IDS = [
    "activated_AT2_to_Krt8_ADI",
    "Krt8_ADI_to_AT1",
    "activated_club_to_Krt8_ADI",
    "activated_club_to_ciliated",
    "activated_club_to_goblet",
    "activated_AT2_to_AT1",
]

# PCA LAP 在 D_reference=10 下审计后得到的基础作用量：
# action_base = action_reference * D_reference
ACTION_BASE = {
    "activated_AT2_to_Krt8_ADI": 0.4213082572,
    "Krt8_ADI_to_AT1": 0.4002624514,
    "activated_club_to_Krt8_ADI": 0.1904457432,
    "activated_club_to_ciliated": 0.2610666722,
    "activated_club_to_goblet": 0.1885937349,
    "activated_AT2_to_AT1": 0.4027080435,
}

DISPLAY_NAMES = {
    "activated_AT2_to_Krt8_ADI": "activated AT2 → Krt8 ADI",
    "Krt8_ADI_to_AT1": "Krt8 ADI → AT1",
    "activated_club_to_Krt8_ADI": "activated club → Krt8 ADI",
    "activated_club_to_ciliated": "activated club → ciliated",
    "activated_club_to_goblet": "activated club → goblet",
    "activated_AT2_to_AT1": "activated AT2 → AT1",
}
