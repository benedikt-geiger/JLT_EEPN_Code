function varargout = system_config(name, varargin)
%SYSTEM_CONFIG Named physical system parameter sets shared by all experiments.
%
%   cfg = system_config('Terrestrial')
%   cfg = system_config('ZR+', 'UseSNR', true)
%   info = system_config('list')              % prints the overview, returns it
%
%   Returns a cfg struct with the physical system parameters only:
%     system_name    canonical preset name (use it to tag result files)
%     symbol_rate    130e9 Bd for every preset
%     linewidth      LO linewidth in Hz
%     D_cd           23e-12/1e-9 in s/(km*m), i.e. 23 ps/(nm*km) (fiber type)
%     fiber_length   in km, derived from D_F / D_cd
%     D_F_ns_per_nm  accumulated dispersion D*L in ns/nm (the preset's primary value)
%     snr_awgn       AWGN SNR of the preset in dB (stored for reference)
%     snr            SNR in dB that is actually simulated, see 'UseSNR'
%   Everything else (num_transmission_symbols, mod_order, oversampling_factor,
%   RRC pulse shape, receiver tuning) stays in the experiment script, and the
%   script still calls init_parameter afterwards.
%
%   SNR convention: cfg.snr = 1300 dB (noise-free) unless 'UseSNR' is true, so
%   that the simulations isolate EEPN. 'UseSNR', true sets cfg.snr = cfg.snr_awgn.
%
%   Presets (all at 130 GBd; N_CD = cfg.CD_memory after init_parameter):
%     ZR             D_F =   2 ns/nm  linewidth = 500 kHz  SNR = 20   dB
%     ZRplus ('ZR+') D_F =  40 ns/nm  linewidth = 150 kHz  SNR = 14   dB
%     Submarine      D_F = 200 ns/nm  linewidth =  10 kHz  SNR = 10   dB
%     Terrestrial    D_F =  54 ns/nm  linewidth = 115 kHz  SNR = 13.3 dB  (alias 'default')
%     legacy_2850km  D_F = 65.55 ns/nm (2850 km * 23 ps/(nm km)), linewidth = 115 kHz,
%                    no SNR; reproduces the results obtained before the presets existed.
%   Source of the first four: the ZR / ZR+ / Submarine slide "Typical
%   parameters for different applications" and the slide "Parameters"
%   (Terrestrial).

    if nargin < 1
        name = 'Terrestrial';
    end

    presets = system_presets();

    if strcmpi(name, 'list')
        info = describe_presets(presets);
        if nargout > 0
            varargout{1} = info;
        end
        return
    end

    p = inputParser;
    addParameter(p, 'UseSNR', false, @(x) (islogical(x) || isnumeric(x)) && isscalar(x));
    parse(p, varargin{:});
    use_snr = logical(p.Results.UseSNR);

    preset = find_preset(presets, name);

    D_cd = 23e-12/(1e-9);                   % Chromatic dispersion parameter in s/(km*m)

    cfg.system_name = preset.name;
    cfg.symbol_rate = 130e9;                % Symbol rate in Baud
    cfg.linewidth = preset.linewidth;       % LO linewidth in Hz
    cfg.D_cd = D_cd;
    cfg.D_F_ns_per_nm = preset.D_F_ns_per_nm;
    % 1 ns/nm = 1 s/m, so D_F in ns/nm equals the accumulated dispersion in s/m.
    cfg.fiber_length = cfg.D_F_ns_per_nm/D_cd;  % Fiber length in km
    cfg.snr_awgn = preset.snr_awgn;
    if use_snr
        if isnan(cfg.snr_awgn)
            error('system_config:NoSNR', 'Preset "%s" has no SNR defined; UseSNR is not possible.', cfg.system_name);
        end
        cfg.snr = cfg.snr_awgn;
    else
        cfg.snr = 1300;                     % SNR in dB (effectively noise-free; isolates EEPN)
    end
    varargout{1} = cfg;
end

function presets = system_presets()
%SYSTEM_PRESETS Table of the named parameter sets (primary values).
%   Columns: name, aliases, D_F [ns/nm], linewidth [Hz], SNR_AWGN [dB], note.
    D_cd_ns_per_nm_km = 23e-12/(1e-9);      % same value as D_cd above (ns/nm per km)
    tbl = {
        'ZR',            {},          2,                     500e3, 20,   'ZR slide'
        'ZRplus',        {'ZR+'},     40,                    150e3, 14,   'ZR+ slide'
        'Submarine',     {},          200,                   10e3,  10,   'Submarine slide'
        'Terrestrial',   {'default'}, 54,                    115e3, 13.3, 'Parameters slide'
        'legacy_2850km', {},          2850*D_cd_ns_per_nm_km, 115e3, NaN, '2850 km * 23 ps/(nm km), noise-free runs before the presets existed'
    };
    presets = cell2struct(tbl, {'name', 'aliases', 'D_F_ns_per_nm', 'linewidth', 'snr_awgn', 'note'}, 2);
end

function preset = find_preset(presets, name)
    name = char(name);
    for k = 1:numel(presets)
        candidates = [{presets(k).name}, presets(k).aliases];
        if any(strcmpi(name, candidates))
            preset = presets(k);
            return
        end
    end
    names = strjoin({presets.name}, ', ');
    error('system_config:UnknownName', 'Unknown system config "%s". Valid names: %s (aliases: ZR+, default).', name, names);
end

function info = describe_presets(presets)
%DESCRIBE_PRESETS Print and return D_F, linewidth, SNR, N_CD and S = linewidth*N_CD/R per preset.
    info = struct('name', {}, 'D_F_ns_per_nm', {}, 'fiber_length', {}, 'linewidth', {}, 'snr_awgn', {}, 'N_CD', {}, 'S', {});
    fprintf('%-14s %9s %10s %11s %8s %8s %10s\n', 'name', 'D_F ns/nm', 'L km', 'linewidth', 'SNR dB', 'N_CD', 'S=nu*N_CD/R');
    for k = 1:numel(presets)
        cfg = system_config(presets(k).name);
        tmp = cfg;
        tmp.num_transmission_symbols = 2;   % placeholder: only the derived scalars are needed
        tmp.oversampling_factor = 2;
        tmp = init_parameter(tmp);
        info(k).name = cfg.system_name;
        info(k).D_F_ns_per_nm = cfg.D_F_ns_per_nm;
        info(k).fiber_length = cfg.fiber_length;
        info(k).linewidth = cfg.linewidth;
        info(k).snr_awgn = cfg.snr_awgn;
        info(k).N_CD = tmp.CD_memory;
        info(k).S = cfg.linewidth*tmp.CD_memory/cfg.symbol_rate;
        fprintf('%-14s %9.2f %10.1f %8.0f kHz %8.1f %8d %10.2e\n', info(k).name, info(k).D_F_ns_per_nm, ...
            info(k).fiber_length, info(k).linewidth/1e3, info(k).snr_awgn, info(k).N_CD, info(k).S);
    end
end
