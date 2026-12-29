# EFDO_predictor.py
import os
import torch
import numpy as np
import yaml
from EFDO import EFDO
from utilities import MatReader, GaussianNormalizer, GaussianNormalizer_out

# --- CONFIGURATION ---
# All files are located relative to this file, not the current folder.
HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, 'config_EFDO.yml')) as f:
    config = yaml.full_load(f)['EFDO_config']
config['TRAIN_PATH'] = os.path.join(HERE, config['TRAIN_PATH'])

# ✅ Set device safely (single GPU if available)
if torch.cuda.is_available():
    device = torch.device("cuda:0")
    print(f"✅ Using GPU: {torch.cuda.get_device_name(0)}")
else:
    device = torch.device("cpu")
    print("⚠️ CUDA not available. Using CPU.")

# --- LOAD DATA NORMALIZERS ---
# The normalizers need only a few numbers from the training set: the mean
# and std of the input, the mean and std of each output channel, and the
# frequency axis. Reading the whole TrainDataSet.mat (several GB) on every
# import is slow, so these values are computed once and cached in
# STATS_PATH. The cache is recomputed automatically when the training file
# (size or modification time) or the relevant config entries change.
STATS_PATH = os.path.join(HERE, 'EFDO_normalizers.pt')
NORMALIZER_EPS = 0.00001   # default eps of GaussianNormalizer(_out)


def _stats_key(config):
    st = os.stat(config['TRAIN_PATH'])
    return {
        'train_file': os.path.basename(config['TRAIN_PATH']),
        'size': int(st.st_size),
        'mtime': int(st.st_mtime),
        'ntrain': int(config['ntrain']),
        'r_train': [int(v) for v in config['r_train']],
        's_train': [int(v) for v in config['s_train']],
        'n_out': int(config['n_out']),
    }


def _compute_stats(config):
    """Same computation as the original code, from the full training set."""
    reader = MatReader(config['TRAIN_PATH'])
    x_train = reader.read_field('sig')
    x_train = x_train[:config['ntrain'], ::config['r_train'][0], ::config['r_train'][1]][:, :config['s_train'][0], :config['s_train'][1]]

    key_map0 = ['rhoxy', 'rhoyx', 'phsxy', 'phsyx']
    y_train_keys = key_map0[:config['n_out']]
    y_train = torch.stack([
        reader.read_field(key)[:config['ntrain'], ::config['r_train'][2], ::config['r_train'][3]][:, :config['s_train'][2], :config['s_train'][3]]
        for key in y_train_keys
    ]).permute(1, 2, 3, 0)

    freq_base = reader.read_field('freq')[0]
    freq = torch.log10(freq_base[::config['r_train'][2]][:config['s_train'][2]]).view(config['s_train'][2], -1)

    x_norm = GaussianNormalizer(x_train)
    y_norm = GaussianNormalizer_out(y_train)
    return {
        'x_mean': x_norm.mean.clone(), 'x_std': x_norm.std.clone(),
        'y_mean': y_norm.mean.clone(), 'y_std': y_norm.std.clone(),
        'freq': freq.clone(),
    }


def _load_or_compute_stats(config):
    have_train = os.path.exists(config['TRAIN_PATH'])
    key = _stats_key(config) if have_train else None
    if os.path.exists(STATS_PATH):
        cached = torch.load(STATS_PATH, map_location='cpu')
        if key is None:
            print(f"⚠️ {config['TRAIN_PATH']} not found; using cached normalizers from {STATS_PATH}")
            return cached
        if cached.get('key') == key:
            print(f"✅ Normalizers loaded from {STATS_PATH}")
            return cached
        print(f"⚠️ Training set or config changed; recomputing {STATS_PATH}")
    if not have_train:
        raise FileNotFoundError(
            f"Neither {config['TRAIN_PATH']} nor {STATS_PATH} found; one is needed for the normalizers.")
    print(f"Computing normalizers from {config['TRAIN_PATH']} (one-off, slow) ...")
    stats = _compute_stats(config)
    stats['key'] = key
    tmp_path = STATS_PATH + '.tmp'
    torch.save(stats, tmp_path)
    os.replace(tmp_path, STATS_PATH)
    print(f"✅ Normalizers saved to {STATS_PATH}")
    return stats


def _make_normalizers(stats):
    # Rebuild the normalizer objects from the cached numbers, without data
    x_norm = GaussianNormalizer.__new__(GaussianNormalizer)
    x_norm.eps = NORMALIZER_EPS
    x_norm.mean = stats['x_mean']
    x_norm.std = stats['x_std']

    y_norm = GaussianNormalizer_out.__new__(GaussianNormalizer_out)
    y_norm.eps = NORMALIZER_EPS
    y_norm.n_out = int(stats['y_mean'].shape[0])
    y_norm.mean = stats['y_mean']
    y_norm.std = stats['y_std']
    return x_norm, y_norm


_stats = _load_or_compute_stats(config)
x_normalizer, y_normalizer = _make_normalizers(_stats)
freq = _stats['freq']

# --- LOAD MODEL ---
modes = config['modes']
width = config['width']
n_out = config['n_out']
layer_sizes = [config['s_train'][0]*config['s_train'][1]] + config['layer_sizes']
layer_fno = config['layer_fno']
layer_ufno = config['layer_ufno']
act_fno = config['act_fno']
init_func = config['init_func']
nLoc = config['s_train'][3]

model = EFDO(modes, modes, width, n_out, layer_sizes, nLoc, init_func, layer_fno, layer_ufno, act_fno)

state_dict = torch.load(os.path.join(HERE, "EFDO_model_epoch_430.pkl"), map_location=device)
model.load_state_dict(state_dict)
model.to(device)
model.eval()

print(f"✅ Model loaded successfully on {device}")

# --- DEFINE PREDICTION FUNCTION ---
def run_prediction(input_data_from_matlab):
    """Run prediction for input data received from MATLAB."""
    # Convert MATLAB input to torch tensor
    if isinstance(input_data_from_matlab, np.ndarray):
        x = torch.from_numpy(np.array(input_data_from_matlab)).float()
    else:
        x = input_data_from_matlab.float()

    # Add batch + channel dimensions
    x = x.unsqueeze(0).unsqueeze(3).to(device)

    # Normalize input
    x = x_normalizer.encode(x)

    with torch.no_grad():
        out = model(x, freq.to(device))
        out = y_normalizer.decode(out)

    # Move result to CPU and convert to numpy
    result = out.squeeze().cpu().numpy()
    return result
