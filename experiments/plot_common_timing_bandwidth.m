function plot_common_timing_bandwidth(result)
%PLOT_COMMON_TIMING_BANDWIDTH Two references, four estimator curves, HIWI.
    figure('Name','Timing estimators: common bandwidth','Position',[100 100 1200 720]);
    hold on;
    labels = {'Sim: phase-based (known LO phase)', 'Sim: data-aided (known Tx symbols)', ...
        'Sim: blind DD, 1 feedback iteration','Sim: blind DD, 2 feedback iterations'};
    colors = [0 0.45 0.74;0 0.5 0.3;0.85 0.4 0.1;0.6 0 0.8];
    markers = {'o','s','^','d'};
    for k = 1:4
        plot(result.cutoffs,result.snr_db(:,k),[markers{k} '-'], ...
            'Color',colors(k,:),'LineWidth',1.8,'DisplayName',labels{k});
    end
    denseCutoffs = logspace(log10(min(result.cutoffs)),log10(max(result.cutoffs)),200);
    denseTheory = timing_bandwidth_theory(result.cfg,denseCutoffs);
    hiwiPenalty = (denseTheory.continuous_power-denseTheory.mean_TR)* ...
        result.cfg.CD_memory^2/((result.cfg.CD_memory+1)^2-1);
    hiwiPower = mean(result.reference_power(:,2)) + hiwiPenalty;
    plot(denseCutoffs,-10*log10(hiwiPower),'k:','LineWidth',2, ...
        'DisplayName','HIWI theory, anchored to simulated TR reference');
    yline(result.reference_snr_db(1),'k--','LineWidth',1.5, ...
        'DisplayName','CPR reference (simulation, no timing correction)');
    yline(result.reference_snr_db(2),'k-.','LineWidth',1.5, ...
        'DisplayName','CPR + ideal TR reference (simulation)');
    set(gca,'XScale','log');
    xlim([min(result.cutoffs) max(result.cutoffs)]);
    xlabel('Common timing low-pass cutoff (Hz)');
    ylabel('SNR from pooled error power (dB)');
    title(sprintf('Timing estimators with AWGN: %.1f dB input SNR',result.cfg.snr));
    subtitle('Identical timing cutoff and compensation filter; fixed estimator windows');
    legend('Location','southoutside','NumColumns',2,'Interpreter','none');
    grid on;
    ax = gca;
    ax.Toolbar.Visible = 'off';
end
