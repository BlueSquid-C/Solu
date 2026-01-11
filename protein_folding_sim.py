import numpy as np
import pandas as pd
from pathlib import Path
import io
import math
import warnings
import json

# 生物信息学与模拟
from Bio import PDB, SeqIO
import openmm as mm
from openmm import app, unit
from pdbfixer import PDBFixer
import plotly.graph_objects as go

# 导入配置
from config import PROTEIN_CONFIG, SIM_CONFIG, OUTPUT_CONFIG

warnings.filterwarnings('ignore')

class CoTranslationalSimulation:
    def __init__(self, p_config, s_config, o_config):
        self.p_config = p_config
        self.s_config = s_config
        self.o_config = o_config
        
        # 创建输出目录
        self.o_config["output_dir"].mkdir(parents=True, exist_ok=True)
        self.o_config["figure_dir"].mkdir(parents=True, exist_ok=True)
        
        self.sequence = self._load_sequence()
        self.ref_ca = self._load_reference_ca()
        
        # 结果容器
        self.baseline_top = None
        self.baseline_pos = None
        self.forcefield = None
        self.cofolding_pos = None
        self.history = None
        self.final_top = None

    def _load_sequence(self):
        for record in SeqIO.parse(self.p_config["fasta_file"], "fasta"):
            print(f"✓ 已加载序列: {record.id} (长度: {len(record.seq)})")
            return str(record.seq)
        return None

    def _load_reference_ca(self):
        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure(self.p_config["name"], self.p_config["pdb_file"])
        model = structure[0]
        ca_coords = np.array([res['CA'].get_coord() for chain in model for res in chain if 'CA' in res])
        print(f"✓ 已加载参考 PDB CA 坐标: {len(ca_coords)} 个原子")
        return ca_coords

    def calculate_rmsd(self, coords1, coords2):
        n = min(len(coords1), len(coords2))
        c1 = coords1[:n] - np.mean(coords1[:n], axis=0)
        c2 = coords2[:n] - np.mean(coords2[:n], axis=0)
        H = c1.T @ c2
        U, S, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
        c2_aligned = c2 @ R
        rmsd = np.sqrt(np.mean(np.sum((c1 - c2_aligned)**2, axis=1)))
        return rmsd, c2_aligned

    def create_distorted_model(self):
        print(f"\n[1/4] 构建扭曲的初始模型...")
        fixer = PDBFixer(filename=str(self.p_config["pdb_file"]))
        
        orig_pos = np.array(fixer.positions.value_in_unit(unit.nanometers))
        top = fixer.topology
        atom_res_indices = [atom.residue.index for atom in top.atoms()]
        
        d_vec = np.array(self.s_config["distortion_vec"])
        distorted_pos = orig_pos.copy()
        for i, res_idx in enumerate(atom_res_indices):
            distorted_pos[i] += res_idx * d_vec
            distorted_pos[i] += np.random.normal(0, self.s_config["distortion_noise"], 3)
            
        fixer.positions = distorted_pos * unit.nanometers
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        
        self.forcefield = app.ForceField('amber14/protein.ff14SB.xml', 'implicit/gbn2.xml')
        modeller = app.Modeller(fixer.topology, fixer.positions)
        modeller.addHydrogens(self.forcefield)
        
        self.baseline_top = modeller.getTopology()
        self.baseline_pos = modeller.getPositions()
        
        # 计算初始扭曲度
        all_coords = np.array(self.baseline_pos.value_in_unit(unit.angstrom))
        curr_ca_idx = [atom.index for atom in self.baseline_top.atoms() if atom.name == 'CA']
        initial_rmsd, _ = self.calculate_rmsd(self.ref_ca, all_coords[curr_ca_idx])
        print(f"✓ 模型构建完成。初始偏差 (RMSD): {initial_rmsd:.2f} Å")
        return initial_rmsd

    def refine_baseline(self):
        print(f"\n[2/4] 执行基线模型全局精炼...")
        kappa = 3.29 * math.sqrt(self.s_config['salt_concentration'])
        system = self.forcefield.createSystem(
            self.baseline_top, 
            nonbondedMethod=app.NoCutoff,
            soluteDielectric=self.s_config['solute_dielectric'],
            solventDielectric=self.s_config['solvent_dielectric'],
            implicitSolventKappa=kappa
        )
        
        integrator = mm.LangevinIntegrator(
            self.s_config['temperature'] * unit.kelvin,
            self.s_config['friction_coeff'] / unit.picosecond,
            self.s_config['step_size'] * unit.picosecond
        )
        simulation = app.Simulation(self.baseline_top, system, integrator)
        simulation.context.setPositions(self.baseline_pos)
        
        # 估算迭代步数（与共翻译步数一致）
        n_growth_steps = (len(self.sequence) - self.s_config['n_residues_init'] + 1)
        base_iter = (n_growth_steps * self.s_config['n_local_iter'] * self.s_config['local_max_iter']) + self.s_config['global_max_iter']
        
        simulation.minimizeEnergy(maxIterations=base_iter, 
                                 tolerance=self.s_config['tolerance']*unit.kilojoules_per_mole/unit.nanometer)
        
        self.baseline_pos = simulation.context.getState(getPositions=True).getPositions()
        
        # 计算精炼后 RMSD
        all_coords = np.array(self.baseline_pos.value_in_unit(unit.angstrom))
        ca_idx = [atom.index for atom in self.baseline_top.atoms() if atom.name == 'CA']
        refined_rmsd, _ = self.calculate_rmsd(self.ref_ca, all_coords[ca_idx])
        print(f"✓ 基线精炼完成。偏差 (RMSD): {refined_rmsd:.2f} Å")
        return refined_rmsd

    def run_cotranslational_folding(self):
        print(f"\n[3/4] 开始共翻译折叠循环...")
        total_res = len(list(self.baseline_top.residues()))
        kappa = 3.29 * math.sqrt(self.s_config['salt_concentration'])
        
        atom_mapping = {(a.residue.index, a.name): a.index for a in self.baseline_top.atoms()}
        self.history = {'chain_length': [], 'positions_list': [], 'rmsd': []}
        
        current_pos_val = self.baseline_pos if isinstance(self.baseline_pos, unit.Quantity) \
                          else np.array(self.baseline_pos) * unit.nanometers

        for length in range(self.s_config['n_residues_init'], total_res + 1):
            print(f"  > 模拟链长: {length}/{total_res}")
            
            # 1. 提取子系统
            m = app.Modeller(self.baseline_top, current_pos_val)
            if length < total_res:
                m.delete(list(m.topology.residues())[length:])
            
            # PDBFixer 修复 C 端的化学断口
            pdb_s = io.StringIO()
            app.PDBFile.writeFile(m.getTopology(), m.getPositions(), pdb_s)
            pdb_s.seek(0)
            fixer = PDBFixer(pdbfile=pdb_s)
            fixer.findMissingResidues(); fixer.findMissingAtoms(); fixer.addMissingAtoms()
            
            sub_top, sub_pos = fixer.topology, fixer.positions
            
            # 2. 局部优化循环
            for _ in range(self.s_config['n_local_iter']):
                system = self.forcefield.createSystem(
                    sub_top, nonbondedMethod=app.NoCutoff,
                    soluteDielectric=self.s_config['solute_dielectric'],
                    solventDielectric=self.s_config['solvent_dielectric'],
                    implicitSolventKappa=kappa
                )
                
                # 添加约束
                if length > self.s_config['n_residues_init'] + (self.s_config['n_free_residues'] - 1):
                    force = mm.CustomExternalForce('k*((x-x0)^2 + (y-y0)^2 + (z-z0)^2)')
                    force.addGlobalParameter('k', self.s_config['k_constraint'] * unit.kilojoule_per_mole / unit.nanometer**2)
                    force.addPerParticleParameter('x0'); force.addPerParticleParameter('y0'); force.addPerParticleParameter('z0')
                    
                    sub_res = list(sub_top.residues())
                    for r_idx in range(length - self.s_config['n_free_residues']):
                        for atom in sub_res[r_idx].atoms():
                            p = sub_pos[atom.index].value_in_unit(unit.nanometer)
                            force.addParticle(atom.index, p)
                    system.addForce(force)
                
                integrator = mm.LangevinIntegrator(
                    self.s_config['temperature'] * unit.kelvin,
                    self.s_config['friction_coeff'] / unit.picosecond,
                    self.s_config['step_size'] * unit.picosecond
                )
                sim = app.Simulation(sub_top, system, integrator)
                sim.context.setPositions(sub_pos)
                sim.minimizeEnergy(maxIterations=self.s_config['local_max_iter'], 
                                  tolerance=self.s_config['tolerance']*unit.kilojoules_per_mole/unit.nanometer)
                sub_pos = sim.context.getState(getPositions=True).getPositions()
            
            # 3. 更新全局
            min_pos_arr = np.array(sub_pos.value_in_unit(unit.nanometer))
            cur_pos_arr = np.array(current_pos_val.value_in_unit(unit.nanometer))
            for atom in sub_top.atoms():
                key = (atom.residue.index, atom.name)
                if key in atom_mapping:
                    cur_pos_arr[atom_mapping[key]] = min_pos_arr[atom.index]
            current_pos_val = cur_pos_arr * unit.nanometer
            
            # 记录进度
            ca_coords = np.array([min_pos_arr[a.index] for a in sub_top.atoms() if a.name == 'CA']) * 10.0
            r_val, _ = self.calculate_rmsd(self.ref_ca[:len(ca_coords)], ca_coords)
            self.history['chain_length'].append(length)
            self.history['positions_list'].append(ca_coords)
            self.history['rmsd'].append(r_val)

        # 4. 全局精炼
        print(f"  > 执行最终全局精炼...")
        sys = self.forcefield.createSystem(self.baseline_top, nonbondedMethod=app.NoCutoff, 
                                          implicitSolventKappa=kappa)
        intg = mm.LangevinIntegrator(self.s_config['temperature']*unit.kelvin, 
                                    self.s_config['friction_coeff']/unit.picosecond, 
                                    self.s_config['step_size']*unit.picosecond)
        f_sim = app.Simulation(self.baseline_top, sys, intg)
        f_sim.context.setPositions(current_pos_val)
        f_sim.minimizeEnergy(maxIterations=self.s_config['global_max_iter'], 
                            tolerance=self.s_config['tolerance']*unit.kilojoules_per_mole/unit.nanometer)
        
        self.cofolding_pos = f_sim.context.getState(getPositions=True).getPositions()
        self.final_top = self.baseline_top
        print(f"✓ 共翻译模拟核心循环完成。")

    def analyze_and_visualize(self, initial_rmsd, base_rmsd):
        print(f"\n[4/4] 结果分析与可视化...")
        
        # 计算最终 RMSD
        f_ca_idx = [a.index for a in self.final_top.atoms() if a.name == 'CA']
        f_pos_ang = np.array(self.cofolding_pos.value_in_unit(unit.angstrom))
        final_rmsd, aligned_f_ca = self.calculate_rmsd(self.ref_ca, f_pos_ang[f_ca_idx])
        
        # 1. 绘制 RMSD 演变
        fig_rmsd = go.Figure()
        fig_rmsd.add_trace(go.Scatter(x=self.history['chain_length'], y=self.history['rmsd'], name='Co-translational RMSD'))
        fig_rmsd.add_hline(y=base_rmsd, line_dash="dash", line_color="gray", annotation_text="Baseline")
        fig_rmsd.update_layout(title="RMSD Evolution vs Protein Length", xaxis_title="Length", yaxis_title="RMSD (Å)")
        fig_rmsd.write_html(self.o_config["figure_dir"] / "rmsd_evolution.html")

        # 2. 生成报告
        report = f"""
============================================================
共翻译折叠模拟实验报告 - {self.p_config['name']}
============================================================

【1. 实验输入】
- 序列文件: {self.p_config['fasta_file']}
- 参考 PDB: {self.p_config['pdb_file']}
- 残基总数: {len(self.sequence)}

【2. 核心参数】
- 初始链长: {self.s_config['n_residues_init']} | 自由残基数: {self.s_config['n_free_residues']}
- 环境温度: {self.s_config['temperature']} K | 盐浓度: {self.s_config['salt_concentration']} M
- 约束系数 k: {self.s_config['k_constraint']} kJ/mol/nm^2

【3. 评估指标 (C-alpha)】
- 初始人工扭曲偏差: {initial_rmsd:.3f} Å
- 基线全局优化后偏差: {base_rmsd:.3f} Å
- 共翻译折叠后最终偏差: {final_rmsd:.3f} Å
- 改进幅度 (Baseline - Model): {base_rmsd - final_rmsd:.3f} Å

【4. 结论】
{'✓ 模拟成功降低了结构偏差，共翻译逻辑有效。' if base_rmsd > final_rmsd else '! 注意：共翻译模拟未见明显改进，请检查参数。'}
============================================================
"""
        with open(self.o_config["output_dir"] / self.o_config["report_file"], 'w', encoding='utf-8') as f:
            f.write(report)
        print(report)
        print(f"✓ 报告已保存至: {self.o_config['output_dir'] / self.o_config['report_file']}")
        print(f"✓ 交互式图表已保存至: {self.o_config['figure_dir']}")

if __name__ == "__main__":
    sim = CoTranslationalSimulation(PROTEIN_CONFIG, SIM_CONFIG, OUTPUT_CONFIG)
    init_r = sim.create_distorted_model()
    base_r = sim.refine_baseline()
    sim.run_cotranslational_folding()
    sim.analyze_and_visualize(init_r, base_r)
