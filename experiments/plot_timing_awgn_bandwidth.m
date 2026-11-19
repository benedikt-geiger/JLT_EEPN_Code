function plot_timing_awgn_bandwidth(result)
%PLOT_TIMING_AWGN_BANDWIDTH Focus on the CPR-to-TR transition with AWGN.
% Xcorr curves retain heuristic symbol-rate / observation-length placement.
    families = cellfun(@(m) m{1},result.modes,'UniformOutput',false);
    values = cellfun(@(m) m{2},result.modes);
    names = {'brickwall','xcorr_fft','blind_xcorr','centered_da','iterative'};
    labels = {'Brick-wall oracle (legacy filter)','Data-aided xcorr (legacy)', ...
        'Blind xcorr (legacy)','Centered data-aided (fine filter)','NEW: iterative blind (fine filter)'};
    colors = [0 0.45 0.74;0.45 0.45 0.45;0.65 0.35 0.15;0 0.5 0.3;0.6 0 0.8];
    figure('Name','Timing recovery bandwidth with AWGN','Position',[100 100 1200 720]);
    hold on;
    for k = 1:numel(names)
        selected = find(strcmp(families,names{k}));
        frequency = values(selected);
        if k > 1
            frequency = result.cfg.symbol_rate./frequency;
        end
        [frequency,order] = sort(frequency);
        selected = selected(order);
        plot(frequency,result.snr_db(selected),'o-','Color',colors(k,:), ...
            'LineWidth',1.5+double(k==5),'DisplayName',labels{k});
    end
    plot(result.theory.cutoffs,-10*log10(result.theory.continuous_power+result.cfg.system_noise_power), ...
        '--','Color',[0 0.45 0.74],'DisplayName','Brick-wall ensemble theory + AWGN');
    yline(result.snr_db(strcmp(families,'cpr_only')),'k--','LineWidth',1.5,'DisplayName','CPR reference (simulation)');
    yline(result.snr_db(strcmp(families,'fine_oracle')),'k-.','LineWidth',1.5, ...
        'DisplayName','TR reference (fine oracle simulation)');
    yline(-10*log10(result.theory.mean_CPR+result.cfg.system_noise_power),':', ...
        'Color',[0.4 0.4 0.4],'DisplayName','CPR ensemble theory + AWGN');
    yline(-10*log10(result.theory.mean_TR+result.cfg.system_noise_power),':', ...
        'Color',[0.4 0.4 0.4],'DisplayName','TR ensemble theory + AWGN');
    set(gca,'XScale','log');
    displayedBlocks = values(ismember(families,names(2:end)));
    xlim([min(result.theory.cutoffs),1.05*max(max(result.theory.cutoffs), ...
        result.cfg.symbol_rate/min(displayedBlocks))]);
    xlabel('Bandwidth (Hz); xcorr: symbol rate / block length (heuristic)');
    ylabel('SNR from pooled error power (dB)');
    title(sprintf('CPR-to-TR transition with AWGN: input SNR %.1f dB',result.cfg.snr));
    subtitle(sprintf('%d seeds, %.0f symbols each; unchanged receiver settings', ...
        numel(result.seeds),result.cfg.num_transmission_symbols));
    legend('Location','southoutside','NumColumns',2,'Interpreter','none');
    grid on;
    ax = gca;
    ax.Toolbar.Visible = 'off';
end
