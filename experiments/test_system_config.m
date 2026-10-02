%TEST_SYSTEM_CONFIG Consistency checks for configs/system_config.m (runs in seconds).
%
%   Checks the primary values of every preset, the derived fiber length and
%   CD memory (N_CD must be even), the aliases, the UseSNR switch and the
%   error on an unknown name.

clear; close all;
addpath('..'); addpath('../configs');

%% Primary values: name, D_F [ns/nm], linewidth [Hz], SNR [dB], expected N_CD
expected = {
    'ZR',            2,      500e3, 20,   270
    'ZRplus',        40,     150e3, 14,   5414
    'Submarine',     200,    10e3,  10,   27068
    'Terrestrial',   54,     115e3, 13.3, 7308
    'legacy_2850km', 65.55,  115e3, NaN,  8872
};

for k = 1:size(expected, 1)
    [name, D_F, nu, snr_awgn, N_CD_expected] = expected{k, :};
    cfg = system_config(name);

    assert(strcmp(cfg.system_name, name));
    assert(cfg.symbol_rate == 130e9);
    assert(cfg.linewidth == nu);
    assert(abs(cfg.D_F_ns_per_nm - D_F) < 1e-9*D_F);
    assert(isequaln(cfg.snr_awgn, snr_awgn));
    assert(cfg.snr == 1300, 'Default must be noise-free.');
    % The physics only depends on D_cd*fiber_length (generate_received_symbols).
    assert(abs(cfg.D_cd*cfg.fiber_length - D_F) < 1e-9*D_F);

    cfg.num_transmission_symbols = 2; cfg.oversampling_factor = 2;
    cfg = init_parameter(cfg);
    assert(mod(cfg.CD_memory, 2) == 0, '%s: CD_memory must be even.', name);
    assert(cfg.CD_memory == N_CD_expected, '%s: CD_memory = %d, expected %d.', name, cfg.CD_memory, N_CD_expected);
    fprintf('%-14s D*L = %7.2f ns/nm, L = %8.1f km, N_CD = %5d: ok\n', name, D_F, ...
        D_F/(23e-12/1e-9), cfg.CD_memory);
end

%% Aliases and case-insensitive lookup
assert(strcmp(system_config('ZR+').system_name, 'ZRplus'));
assert(strcmp(system_config('zrplus').system_name, 'ZRplus'));
assert(strcmp(system_config('default').system_name, 'Terrestrial'));
assert(strcmp(system_config().system_name, 'Terrestrial'));

%% UseSNR switch
cfg = system_config('ZRplus', 'UseSNR', true);
assert(cfg.snr == 14);
cfg = system_config('Submarine', 'UseSNR', true);
assert(cfg.snr == 10);
assert(system_config('Submarine').snr == 1300);
assert_error(@() system_config('legacy_2850km', 'UseSNR', true), 'system_config:NoSNR');

%% Unknown name
assert_error(@() system_config('Metro'), 'system_config:UnknownName');

%% Overview table
info = system_config('list');
assert(numel(info) == size(expected, 1));
assert(all(mod([info.N_CD], 2) == 0));

disp('test_system_config: all checks passed.');

function assert_error(fn, identifier)
    try
        fn();
    catch err
        assert(strcmp(err.identifier, identifier), 'Expected %s, got %s.', identifier, err.identifier);
        return
    end
    error('Expected error %s, but none was thrown.', identifier);
end
