function plot_timing_bandwidth_comparison(result)
%PLOT_TIMING_BANDWIDTH_COMPARISON Redraw saved paired sweep results.
    families = cellfun(@(m) m{1}, result.modes, 'UniformOutput', false);
    values = cellfun(@(m) m{2}, result.modes);
    theory = result.theory;
    noise = result.cfg.system_noise_power;
    figure('Name','Timing recovery bandwidth and block-length comparison');
    tiledlayout(2,2);
    nexttile;
    hold on;
    draw('brickwall','Brick-wall oracle (legacy filter)',1);
    draw('symbolsync','Zero-Crossing PLL',result.cfg.symbol_rate);
    draw('symbolsync_mm','Mueller-Muller PLL',result.cfg.symbol_rate);
    draw_heuristic('xcorr_fft','Data-aided xcorr (heuristic bandwidth)',[0.45 0.45 0.45],1);
    draw_heuristic('blind_xcorr','Blind xcorr, legacy (heuristic bandwidth)',[0.65 0.35 0.15],1);
    draw_heuristic('centered_da','Centered data-aided, fine filter (heuristic bandwidth)',[0 0.5 0.3],1.5);
    draw_heuristic('iterative','NEW: iterative blind (heuristic bandwidth)',[0.6 0 0.8],2.5);
    plot(theory.cutoffs,-10*log10(theory.continuous_power+noise),'--','DisplayName','Ensemble theory (continuous)');
    plot(theory.cutoffs,-10*log10(theory.grid_power+noise),':','DisplayName','Theory (FFT grid, with DC)');
    references();
    xlabel('Bandwidth (Hz); xcorr placement: symbol rate / block length (heuristic)');
    title('SNR vs. bandwidth: physical and heuristic parameters');
    if any(isinf(result.snr_ci95(:)))
        subtitle('Some PLL upper confidence bounds are unbounded');
    end
    decorate();
    nexttile;
    hold on;
    draw('xcorr_fft','Data-aided xcorr (legacy)',1);
    draw('blind_xcorr','Blind xcorr (legacy)',1);
    draw('centered_da','Centered data-aided (fine filter)',1);
    draw('iterative','Iterative blind (fine filter)',1);
    draw('block_oracle','Matched block-average oracle (fine filter)',1);
    references();
    xlabel('Estimator observation block (symbols)');
    title('Feedforward estimators: block length is not a cutoff');
    decorate();
    nexttile;
    selected = find(ismember(families,{'full_tr','fine_oracle','cpr_only'}));
    gap = 10*log10(result.power(:,selected)./result.model_power(:,selected));
    if numel(result.seeds) > 1
        margin = tinv(0.975,numel(result.seeds)-1)*std(gap,0,1)/sqrt(numel(result.seeds));
    else
        margin = nan(1,numel(selected));
    end
    errorbar(1:numel(selected), mean(gap,1), margin,'o');
    xlim([0.5 numel(selected)+0.5]);
    xticks(1:numel(selected));
    xticklabels({'Legacy oracle','Fine oracle','CPR only'});
    yline(0,':');
    ylabel('Simulation / paired model power (dB)');
    title('Paired reference gaps with 95% seed intervals');
    grid on;
    nexttile;
    semilogy(theory.frequency,theory.slope_psd,'DisplayName','Discrete-window theory');
    hold on;
    semilogy(result.welch_frequency,result.welch,'DisplayName','Welch, first seed');
    xlim([-5,5]*result.cfg.symbol_rate/result.cfg.CD_memory);
    xlabel('Temporal frequency (Hz)');
    ylabel('Raw slope PSD per Hz');
    title('PSD in matching units; DC retained');
    legend('Location','best');
    grid on;

    function draw(family, label, scale)
        selected = strcmp(families,family);
        y = result.snr_db(selected);
        interval = result.snr_ci95(:,selected);
        errorbar(values(selected)*scale,y,y-interval(1,:),interval(2,:)-y, ...
            'o-','DisplayName',label);
    end
    function draw_heuristic(family, label, color, width)
        selected = find(strcmp(families,family));
        [frequency, order] = sort(result.cfg.symbol_rate./values(selected));
        selected = selected(order);
        y = result.snr_db(selected);
        interval = result.snr_ci95(:,selected);
        errorbar(frequency,y,y-interval(1,:),interval(2,:)-y, ...
            'd-','Color',color,'LineWidth',width,'DisplayName',label);
    end
    function references()
        yline(result.snr_db(strcmp(families,'cpr_only')),':','DisplayName','CPR simulation');
        yline(-10*log10(theory.mean_CPR+noise),'--','DisplayName','CPR ensemble theory');
        yline(-10*log10(theory.mean_TR+noise),'--','DisplayName','Full TR ensemble theory');
        yline(result.snr_db(strcmp(families,'full_tr')),':','DisplayName','Legacy oracle simulation');
        yline(result.snr_db(strcmp(families,'fine_oracle')),':','DisplayName','Fine oracle simulation');
    end
    function decorate()
        set(gca,'XScale','log');
        ylabel('Pooled mean SNR (dB), 95% seed intervals');
        legend('Location','best','Interpreter','none');
        grid on;
    end
end

