#!/usr/bin/env bash
# ==============================================================================
# 00_cloud_env_setup.sh
# 适用系统：Ubuntu 20.04 / 22.04（AutoDL / 阿里云 / 腾讯云，建议 64GB+ 内存实例）
# 作用：一键配置 R 单细胞环境（Seurat/Harmony/scMetabolism/msigdbr）与 Python 环境（MEBOCOST/Scanpy）
# ==============================================================================

set -eo pipefail

echo ">>> [1/5] 检查基础系统依赖（用于编译 R 包与 HDF5 读取）..."
sudo apt-get update -y
sudo apt-get install -y \
  git wget curl build-essential \
  libcurl4-openssl-dev libssl-dev libxml2-dev \
  libhdf5-dev libgeos-dev libgdal-dev libudunits2-dev \
  libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
  libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev

# 如尚未安装 Miniconda，自动安装到 ~/miniconda3
if ! command -v conda &> /dev/null; then
  echo ">>> [2/5] 安装 Miniconda..."
  installer=$(mktemp)
  wget -q https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O "$installer"
  bash "$installer" -b -p "$HOME/miniconda3"
  rm -f "$installer"
  eval "$("$HOME/miniconda3/bin/conda" shell.bash hook)"
  conda init bash
else
  eval "$(conda shell.bash hook)"
fi

echo ">>> [3/5] 配置国内镜像源（可选，如使用海外服务器可注释）..."
conda config --set show_channel_urls yes

echo ">>> [4/5] 创建并安装 R 生物信息学环境 (r_dkd)..."
conda create -y -n r_dkd -c conda-forge -c bioconda \
  r-base=4.3.3 \
  r-seurat=5.1.0 \
  r-harmony \
  r-devtools \
  r-data.table \
  r-msigdbr \
  r-ggplot2 \
  r-patchwork \
  r-dplyr \
  r-matrix \
  r-hdf5r \
  r-rsvd \
  bioconductor-geoquery \
  bioconductor-org.hs.eg.db \
  bioconductor-aucell \
  bioconductor-gseabase \
  bioconductor-gsva

conda activate r_dkd
Rscript -e '
  options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
  if (!requireNamespace("VISION", quietly = TRUE)) {
    devtools::install_github("YosefLab/VISION@v3.0.2", upgrade = "never")
  }
  if (!requireNamespace("scMetabolism", quietly = TRUE)) {
    devtools::install_github("wu-yc/scMetabolism", upgrade = "never")
  }
  cat("R 环境关键包检查:\n")
  print(sapply(c("Seurat", "harmony", "GEOquery", "org.Hs.eg.db", "msigdbr", "scMetabolism", "AUCell"), requireNamespace, quietly = TRUE))
'
conda deactivate

echo ">>> [5/5] 创建并安装 Python MEBOCOST 环境 (mebocost)..."
conda create -y -n mebocost python=3.12
conda activate mebocost

pip install --upgrade pip
pip install scanpy anndata pandas numpy scipy matplotlib seaborn

mkdir -p "$HOME/tools"
if [ ! -d "$HOME/tools/MEBOCOST" ]; then
  git clone https://github.com/kaifuchenlab/MEBOCOST.git "$HOME/tools/MEBOCOST"
fi
(
  cd "$HOME/tools/MEBOCOST"
  pip install -r requirements.txt
  # 关键步骤：生成包含实际绝对路径的 mebocost.conf 并安装
  python -c "
import os, configparser
base = os.path.abspath('.')
cf = configparser.ConfigParser()
cf.read('src/mebocost.conf')
for sec in cf.sections():
    for k, v in cf.items(sec):
        cf.set(sec, k, os.path.join(base, v.split('#')[0].strip()))
with open('mebocost.conf', 'w') as f:
    cf.write(f)
"
  python -m pip install --no-build-isolation --no-deps .
)

python -c "from mebocost import mebocost; print('MEBOCOST imported successfully!')"

echo "=================================================================="
echo "全部环境部署完成！"
echo "运行 R 脚本前执行:   conda activate r_dkd"
echo "运行 Python 脚本前执行: conda activate mebocost"
echo "=================================================================="
