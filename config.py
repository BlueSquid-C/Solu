from pathlib import Path

# =============================================================================
# 实验输入配置 (更改在此处以测试不同的蛋白)
# =============================================================================
PROTEIN_CONFIG = {
    "name": "TC5b",                  # 蛋白质名称
    "fasta_file": "rcsb_pdb_1L2Y.fasta", # 序列文件路径
    "pdb_file": "1L2Y.pdb",          # 参考结构文件路径
}

# =============================================================================
# 物理与模拟核心参数
# =============================================================================
SIM_CONFIG = {
    # 共翻译生长参数
    "n_residues_init": 5,          # 初始合成的残基数
    "n_local_iter": 15,            # 每个生长步的优化迭代次数
    "n_free_residues": 5,          # 靠近 C 端保持自由的残基数
    
    # 扭曲强度参数 (反映从 PDB 开始时的形变程度)
    "distortion_vec": [0.1, 0.1, 0.1], # 每个残基线性偏移 (nm)
    "distortion_noise": 0.01,          # 坐标随机抖动标准差 (nm)

    # 物理环境
    "temperature": 310,            # 模拟温度 (K)
    "friction_coeff": 1.0,         # Langevin 积分器摩擦系数 (1/ps)
    "step_size": 0.002,            # 步长 (ps)
    "k_constraint": 200.0,         # 约束力常数 (kJ/mol/nm^2)
    
    # 能量优化收敛控制
    "local_max_iter": 200,         # 局部优化最大迭代数
    "global_max_iter": 2000,       # 共翻译全局精炼最大迭代数
    "tolerance": 1.0,              # 能量梯度收敛阈值 (kJ/mol/nm)
    
    # 隐式溶剂参数 (GBn2)
    "solute_dielectric": 1.0,      # 溶质介电常数
    "solvent_dielectric": 78.5,    # 溶剂介电常数
    "salt_concentration": 0.15,    # 生理盐浓度 (M)
}

# =============================================================================
# 输出配置
# =============================================================================
OUTPUT_CONFIG = {
    "output_dir": Path("simulation_results"),
    "figure_dir": Path("simulation_results/figures"),
    "report_file": f"experiment_report_{PROTEIN_CONFIG['name']}.txt",
    "save_html": True              # 是否生成 Plotly HTML 图表
}
