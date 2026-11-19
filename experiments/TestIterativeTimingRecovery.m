classdef TestIterativeTimingRecovery < matlab.unittest.TestCase
%TESTITERATIVETIMINGRECOVERY Public-interface and discrete-theory contracts.
    properties
        Cfg
        Rx
        Tx
    end
    methods (TestMethodSetup)
        function setup(test)
            root = fileparts(fileparts(mfilename('fullpath')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'configs')));
            previousRng = rng;
            test.addTeardown(@() rng(previousRng));
            rng(91);
            cfg = struct('CD_memory',20,'num_transmission_symbols',4096, ...
                'symbol_rate',130e9,'linewidth',115e3,'mod_order',16, ...
                'CPR_BPS_num_test_phases',8);
            cfg = timing_recovery_preset(cfg,'terrestrial_iterative');
            cfg.CPR_window_length = 31;
            cfg.compensation_filter_taps = 8;
            cfg.compensation_block_length = 64;
            cfg.timing_recovery_blind_xcorr_block_length = 128;
            cfg.timing_recovery_blind_xcorr_akf_length = 7;
            test.Cfg = cfg;
            test.Tx = qammod(randi([0 15],4096,1),16,'UnitAveragePower',true);
            test.Rx = test.Tx.*exp(1j*(1.2 + 0.05*sin((1:4096).'/100)));
        end
    end
    methods (Test)
        function exactTheoryEndpoints(test)
            theory = timing_bandwidth_theory(test.Cfg,[0 test.Cfg.symbol_rate/2]);
            test.verifyEqual(theory.continuous_power,[theory.mean_CPR theory.mean_TR],'AbsTol',1e-16);
        end
        function projectionVarianceIdentity(test)
            theory = timing_bandwidth_theory(test.Cfg,0);
            slopeVariance = 2*pi*test.Cfg.linewidth/test.Cfg.symbol_rate*sum(theory.increment_kernel.^2);
            test.verifyEqual(theory.mean_CPR-theory.mean_TR, ...
                theory.projection_gain*slopeVariance,'AbsTol',1e-16);
        end
        function nonzeroDC(test)
            theory = timing_bandwidth_theory(test.Cfg,0);
            expectedDC = 2*pi*test.Cfg.linewidth/test.Cfg.symbol_rate^2;
            test.verifyEqual(theory.slope_psd(theory.frequency==0),expectedDC,'RelTol',1e-12);
            expectedReduction = theory.projection_gain*expectedDC* ...
                test.Cfg.symbol_rate/test.Cfg.num_transmission_symbols;
            test.verifyEqual(theory.mean_CPR-theory.grid_power,expectedReduction,'AbsTol',1e-16);
        end
        function blindIgnoresLOAndOversampledInput(test)
            first = timing_recovery(test.Rx,[],[],[],test.Cfg);
            second = timing_recovery(test.Rx,NaN,[],NaN,test.Cfg);
            test.verifyEqual(first,second);
        end
        function transmitReferenceOnlySelectsGlobalRotation(test)
            [blind,model,bfit] = timing_recovery(test.Rx,[],[],[],test.Cfg);
            [aligned,~,afit] = timing_recovery(test.Rx,[],test.Tx,[],test.Cfg);
            rotation = round(angle(sum(conj(blind).*aligned))/(pi/2))*(pi/2);
            test.verifyEqual(aligned,blind*exp(1j*rotation),'AbsTol',1e-12);
            test.verifyEqual(afit.slope,bfit.slope,'AbsTol',1e-12);
            test.verifyEmpty(model);
        end
        function rejectsInsufficientFilterGuard(test)
            cfg = test.Cfg;
            cfg.compensation_filter_taps = 17;
            test.verifyError(@() timing_recovery(test.Rx,[],[],[],cfg),'timing_recovery:FilterGeometry');
        end
        function rejectsShortRecord(test)
            test.verifyError(@() timing_recovery(test.Rx(1:64),[],[],[],test.Cfg),'timing_recovery:ShortRecord');
        end
        function reportsWrittenRegion(test)
            [output,~,fit] = timing_recovery(test.Rx,[],[],[],test.Cfg);
            valid = fit.diagnostics.valid_range;
            test.verifyEqual(valid,[17 4080]);
            test.verifyEqual(output([1:16 4081:4096]),zeros(32,1));
            test.verifyTrue(all(isfinite(output)));
        end
        function presetPreservesChannel(test)
            cfg = timing_recovery_preset(test.Cfg,'terrestrial_iterative');
            test.verifyEqual(cfg.CD_memory,test.Cfg.CD_memory);
            test.verifyEqual(cfg.linewidth,test.Cfg.linewidth);
            test.verifyEqual(cfg.symbol_rate,test.Cfg.symbol_rate);
        end
        function zeroTimingCorrectionEqualsCPR(test)
            cfg = test.Cfg;
            cfg.oversampling_factor = 2;
            cfg.timing_recovery_mode = 'phase_based';
            cfg.CPR_mode = 'phase_based';
            phase = 0.1*sin((1:8192).'/200);
            [~,~,fit] = timing_recovery(test.Rx,[],[],phase,cfg);
            noTiming = apply_a1_correction(test.Rx,fit.phase_estimate, ...
                zeros(size(test.Rx)),fit.half_window,cfg);
            cpr = CPR(test.Rx,[],phase,cfg);
            valid = 101:3996;
            test.verifyEqual(noTiming(valid),cpr(valid),'AbsTol',1e-9);
        end
        function nyquistCutoffPreservesIterativeOutput(test)
            original = timing_recovery(test.Rx,[],[],[],test.Cfg);
            cfg = test.Cfg;
            cfg.timing_recovery_cutoff_hz = cfg.symbol_rate/2;
            filtered = timing_recovery(test.Rx,[],[],[],cfg);
            test.verifyEqual(filtered,original);
        end
        function zeroCutoffKeepsOnlyConstantTiming(test)
            cfg = test.Cfg;
            cfg.timing_recovery_cutoff_hz = 0;
            [~,~,fit] = timing_recovery(test.Rx,[],[],[],cfg);
            test.verifyEqual(fit.slope,repmat(fit.slope(1),size(fit.slope)),'AbsTol',1e-14);
        end
        function limitedTimingIncreasesPhaseBasedModelPower(test)
            cfg = test.Cfg;
            cfg.oversampling_factor = 2;
            cfg.timing_recovery_mode = 'phase_based';
            phase = 0.1*sin((1:8192).'/200);
            [~,fullPower] = timing_recovery(test.Rx,[],[],phase,cfg);
            cfg.timing_recovery_cutoff_hz = 0;
            [~,limitedPower] = timing_recovery(test.Rx,[],[],phase,cfg);
            test.verifyGreaterThan(mean(limitedPower(101:3996)),mean(fullPower(101:3996)));
        end
    end
end
