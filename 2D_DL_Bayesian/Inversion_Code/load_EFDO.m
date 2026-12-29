function EFDO = load_EFDO()
%LOAD_EFDO  Prepare Python and return the EFDO surrogate module.
%   EFDO = LOAD_EFDO() works from any current folder. It uses the Python set
%   in PYENV. To choose another one (once, in a fresh MATLAB session):
%       pyenv('Version', 'C:\path\to\python.exe')
%
%   By default Python runs inside MATLAB, which is fastest. If its libraries
%   clash with MATLAB's (HDF5, OpenMP, MKL), restart MATLAB and run once
%       pyenv('ExecutionMode', 'OutOfProcess')
%   This keeps Python in a separate process; each prediction is slower.

folder = fileparts(mfilename('fullpath'));

pe = pyenv;
if strlength(pe.Version) == 0
    error('load_EFDO:noPython', ['MATLAB found no Python. Install a version ' ...
        'supported by your MATLAB release, then run\n' ...
        '    pyenv(''Version'', ''C:\\path\\to\\python.exe'')']);
end

% Report all missing packages at once, with the command that installs them
modules  = ["numpy", "torch", "scipy", "yaml"];
packages = ["numpy", "torch", "scipy", "pyyaml"];
util = py.importlib.import_module('importlib.util');
missing = arrayfun(@(m) isa(util.find_spec(m), 'py.NoneType'), modules);
if any(missing)
    pe = pyenv;
    error('load_EFDO:missingPackages', ...
        'Python packages missing. In a terminal run:\n    "%s" -m pip install %s', ...
        pe.Executable, strjoin(packages(missing), ' '));
end

if count(py.sys.path, folder) == 0
    insert(py.sys.path, int32(0), folder);
end
try
    EFDO = py.importlib.import_module('EFDO_predictor');
catch err
    pe = pyenv;
    if pe.ExecutionMode == "InProcess" && contains(err.message, {'DLL', 'OMP:'})
        error('load_EFDO:libraryClash', ['A Python library clashes with one ' ...
            'inside MATLAB. Restart MATLAB, run\n' ...
            '    pyenv(''ExecutionMode'', ''OutOfProcess'')\n' ...
            'and run again.\n\nOriginal error: %s'], err.message);
    end
    rethrow(err);
end
end
