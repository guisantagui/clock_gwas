#!/usr/bin/bash --login
#SBATCH --job-name=Jupyter
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=batch
#SBATCH --time=2-00:00:00   # up to 2 days allowed
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err


set -euo pipefail


print_error_and_exit() { echo "***ERROR*** $*"; exit 1; }

# Force purge modules to avoid mixing module Python with micromamba env
module --force purge || true

# Activate micromamba-managed env
if command -v micromamba >/dev/null 2>&1; then
  eval "$(micromamba shell hook --shell bash)"
  micromamba activate scrna_env
else
  export PATH="/mnt/aiongpfs/users/gsantamaria/micromamba/envs/scrna_env/bin:$PATH"
fi

KERNEL_DIR="$HOME/.local/share/jupyter/kernels/scrna_env"
if [ ! -d "${KERNEL_DIR}" ]; then
  echo "Registering scrna_env kernel..."
  python -m ipykernel install --user --name scrna_env --display-name "scrna_env"
else
  echo "Kernel scrna_env already registered."
fi

# Sanity checks
echo "----- Sanity checks -----"
echo "Loaded modules (after purge):"
module list 2>&1 || true
echo "which python: $(which python || true)"
echo "python -V: $(python -V 2>&1 || true)"
echo "which jupyter: $(which jupyter || true)"
echo "which jupyter-lab: $(which jupyter-lab || true)"
echo "jupyter --version: $(jupyter --version 2>&1 || true)"
echo "jupyter lab --version: $(jupyter lab --version 2>&1 || true || true)"
echo "------------------------"

# If jupyter-lab binary is missing, try to install jupyterlab into the env (best-effort)
if ! command -v jupyter-lab >/dev/null 2>&1; then
  echo "jupyter-lab not found in env. Attempting to install jupyterlab into the env (pip)..."
  # Try pip install; if network blocked, this will fail (but won't break other work)
  python -m pip install --upgrade --no-cache-dir pip || true
  python -m pip install --upgrade --no-cache-dir jupyterlab ipykernel || true
  echo "Post-install check:"
  echo "which jupyter-lab: $(which jupyter-lab || true)"
  jupyter lab --version 2>&1 || true
fi

# Final check
if ! command -v jupyter-lab >/dev/null 2>&1; then
  echo "***ERROR*** jupyter-lab is still not available in the environment."
  echo "You can either (1) ensure the scrna_env env contains jupyterlab, or (2) use the cluster module-provided Jupyter (see notes)."
  exit 1
fi

declare loopback_device="127.0.0.1"
declare port="8888"
declare connection_instructions="connection_instructions.log"

# Start jupyter lab with env's binary
jupyter lab --ip=${loopback_device} --port=${port} --no-browser &
lab_pid=$!

# Save connection instructions
echo "# Connection instructions" > "${connection_instructions}"
echo "" >> "${connection_instructions}"
echo "To access the jupyter notebook execute on your personal machine:" >> "${connection_instructions}"
echo "ssh -N -J ${USER}@access-iris.uni.lu:8022 -L ${port}:${loopback_device}:${port} ${USER}@$(hostname -i)" >> "${connection_instructions}"
echo "" >> "${connection_instructions}"
echo "If you have a special ssh key:" >> "${connection_instructions}"
echo "ssh -i ~/.ssh/id_ed25519 -N -J ${USER}@access-iris.uni.lu:8022 -L ${port}:${loopback_device}:${port} ${USER}@$(hostname -i)" >> "${connection_instructions}"
echo "" >> "${connection_instructions}"
echo "Then navigate to:" >> "${connection_instructions}"

# wait a moment and record token/URL
sleep 3
jupyter lab list 2>&1 | grep -E '\?token=' || true
jupyter lab list 2>&1 \
    | grep -E '\?token=' \
    | awk 'BEGIN {FS="::"} {gsub("[ \t]*","",$1); print $1}' \
    | sed -r 's/([0-9]{1,3}\.){3}[0-9]{1,3}/127.0.0.1/g' \
    >> "${connection_instructions}" || true

# Print some debug info
echo -e '\n===\n'
echo "AVAILABLE LABS"
jupyter lab list || true
echo -e '\n===\n'
echo "CONFIGURATION PATHS"
jupyter --paths || true
echo -e '\n===\n'
echo "KERNEL SPECIFICATIONS"
jupyter kernelspec list || true

# Install the kernelspec for the user if not already present
KERNEL_DIR="$HOME/.local/share/jupyter/kernels/scrna_env"
if [ ! -d "${KERNEL_DIR}" ]; then
  echo "Registering scrna_env kernel..."
  python -m ipykernel install --user --name scrna_env --display-name "scrna_env"
else
  echo "Kernel scrna_env already registered."
fi
# Wait for the user to terminate the lab
wait ${lab_pid}