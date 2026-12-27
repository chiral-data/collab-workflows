# Use NVIDIA CUDA base image compatible with UFold requirements
FROM nvidia/cuda:11.8.0-cudnn8-runtime-ubuntu22.04

# Set environment variables
ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

# Install system dependencies including OpenCV requirements
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3.11 \
    python3.11-dev \
    python3-pip \
    git \
    wget \
    build-essential \
    libgl1-mesa-glx \
    libglib2.0-0 \
    libsm6 \
    libxext6 \
    libxrender-dev \
    libgomp1 \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Create symbolic links for python
RUN ln -sf /usr/bin/python3.11 /usr/bin/python3
RUN ln -sf /usr/bin/python3.11 /usr/bin/python

# Upgrade pip
RUN python -m pip install --no-cache-dir --upgrade pip

# Install PyTorch 2.0.1 with CUDA 11.8 support (matching UFold requirements)
RUN pip install --no-cache-dir \
    torch==2.0.1 \
    torchvision==0.15.2 \
    --index-url https://download.pytorch.org/whl/cu118

# Install UFold dependencies with exact versions from UFold.yaml
RUN pip install --no-cache-dir \
    numpy==1.24.3 \
    pandas==2.1.1 \
    scipy==1.11.3 \
    opencv-python-headless==4.8.1.78 \
    matplotlib==3.8.0 \
    scikit-learn==1.3.0 \
    huggingface-hub==0.17.3 \
    timm==0.9.7 \
    munch

# UFold is pinned: the weights and the patch below match this commit.
WORKDIR /opt
RUN git clone https://github.com/uci-cbcl/UFold.git \
    && git -C UFold checkout --quiet 75bd9acc83826059682dfca9d3659df66b132cd1

# ufold_predict.py loads only this checkpoint, from the authors' Google Drive (linked
# in their README). Their data/ folder is benchmark sets, which prediction doesn't read.
RUN wget -q -O /opt/UFold/models/ufold_train_alldata.pt \
    "https://drive.usercontent.google.com/download?id=1DJDkKwZNdt-cwKPkDxu3ErWqoTK2k7uy&export=download&confirm=t" \
    && echo "ea84411dd59f230b0a79d984c116dad8c8a75bef1b9d0079376b581d0cdae64b  /opt/UFold/models/ufold_train_alldata.pt" | sha256sum -c -

# Make ufold_predict.py run here. Upstream hard-codes the second GPU, uses CUDA in
# forked data-loader workers, and draws figures with a VARNA jar it doesn't ship
# (so results/save_varna_fig stays empty).
RUN sed -i \
    -e 's/torch.cuda.set_device(1)/torch.cuda.is_available() and torch.cuda.set_device(0)/' \
    -e "s/map_location='cuda:1'/map_location='cpu'/" \
    -e 's/cuda:1/cuda:0/' \
    -e "s/'num_workers': 6/'num_workers': 0/" \
    -e 's/^\( *\)subprocess.Popen(\["java".*/\1pass/' /opt/UFold/ufold_predict.py \
    && ! grep -nE "cuda:1|set_device\(1\)|'num_workers': 6|^ *subprocess.Popen" /opt/UFold/ufold_predict.py

# Add UFold to Python path
ENV PYTHONPATH="/opt/UFold:${PYTHONPATH}"

# Create a working directory
WORKDIR /workspace

# Default command, used for verification
CMD ["python", "/opt/UFold/ufold_predict.py", "--help"]