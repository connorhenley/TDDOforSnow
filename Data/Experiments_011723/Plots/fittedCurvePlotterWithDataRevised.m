ebcf = @(t, s, a, b, c, d) (4*a/3).*d.*((c*t).^-2.5)...
    .*exp(-b*t)...
    .*exp(-(s.^2 + d)./(2*c*t))...
    .*(1 + (7/3)*exp(-20*d./(9*c*t)));

Rebcf_fits_640 = zeros(length(betas_640), length(tt_640));
yys_640 = data640(ix_t0_640:(ix_t0_640+num_bins_640-1), ix_ss_640)';
bgs_640 = mean(data640(noise_start_640:noise_stop_640, ix_ss_640), 1);
tt_640 = bin_size_640*(0:(length(yy_640)-1));

for ii = 1:length(betas_640)

    ix_ss = ix_ss_640(ii);
    ss = ss_640(ii);

    Rebcf_fits_640(ii, :) = ebcf(tt_640, ss, ...
        alphas_640(ii), betas_640(ii), gammas_640(ii), deltas_640(ii));
end

colors = lines(4);
%colors = cool(4);
%lgd_txt{1} = 'Data';

%figure; semilogy(1e9*tt_640, yys_640, 'LineStyle', 'none', 'Marker', '.', 'MarkerEdgeColor', 'k', 'MarkerSize', 12);
%figure; semilogy(1e9*repmat(tt_640, 1, 4), reshape(yys_640', 1, []), 'LineStyle', 'none', 'Marker', '.', 'MarkerEdgeColor', 'k', 'MarkerSize', 12);
%figure; semilogy(1e9*tt_640, yys_640, 'Linewidth', 3, 'Color', 'k'); %[0.6000    0.6000    0.6000]);%linecolors(1, :))

for ii = 1:4
    if ii == 1
        figure; semilogy(1e9*tt_640, yys_640(ii, :), 'LineStyle', 'none', 'Marker', '.', 'MarkerEdgeColor', colors(ii, :), 'MarkerSize', 12, 'MarkerEdgeAlpha', 0.5);        
    else
        hold on; semilogy(1e9*tt_640, yys_640(ii, :), 'LineStyle', 'none', 'Marker', '.', 'MarkerEdgeColor', colors(ii, :), 'MarkerSize', 12, 'MarkerEdgeAlpha', 0.5);        
    end
    lgd_txt{ii} = ['s = ' num2str(100*ss_640(ii)) ' cm'];
end

for ii = 1:4
    hold on; semilogy(1e9*tt_640, Rebcf_fits_640(ii, :) + bgs_640(ii)', 'Linewidth', 1.5, 'Color', colors(ii, :));%linecolors(2, :), 'LineStyle','-')    
    lgd_txt{4+ii} = ['s = ' num2str(100*ss_640(ii)) ' cm'];
end
title('Curve Fits, 640 nm')
xlabel('Time (ns)')
ylabel('Counts')
grid on
% ylim([10 2e6])
% xlim([0 75])
set(gca, 'FontSize', 12)
legend(lgd_txt)

%%

Rebcf_fits_905 = zeros(length(betas_905), length(tt_905));
yys_905 = data905(ix_t0_905:(ix_t0_905+num_bins_905-1), ix_ss_905)';
bgs_905 = mean(data905(noise_start_905:noise_stop_905, ix_ss_905), 1);
tt_905 = bin_size_905*(0:(length(yy_905)-1));

for ii = 1:length(betas_905)

    ix_ss = ix_ss_905(ii);
    ss = ss_905(ii);

    Rebcf_fits_905(ii, :) = ebcf(tt_905, ss, ...
        alphas_905(ii), betas_905(ii), gammas_905(ii), deltas_905(ii));
end

% figure; semilogy(1e9*tt_905, yys_905, 'Linewidth', 1)
% hold on; semilogy(1e9*tt_905, Rebcf_fits_905 + bgs_905', 'Linewidth', 1)
% title('Independent Fits, 905 nm')
% xlabel('Time (ns)')
% ylabel('Counts')
% grid on

colors = cool(4);
lgd_txt{1} = 'Data';

figure; semilogy(1e9*repmat(tt_905, 1, 4), reshape(yys_905', 1, []), 'LineStyle', 'none', 'Marker', '.', 'MarkerEdgeColor', 'k', 'MarkerSize', 12);
for ii = 1:4
    hold on; semilogy(1e9*tt_905, Rebcf_fits_905(ii, :) + bgs_905(ii)', 'Linewidth', 1.5, 'Color', colors(ii, :));%linecolors(2, :), 'LineStyle','-')
    lgd_txt{ii+1} = ['s = ' num2str(100*ss_905(ii)) ' cm'];
end
title('Curve Fits, 905 nm')
xlabel('Time (ns)')
ylabel('Counts')
grid on
% ylim([10 2e6])
% xlim([0 75])
set(gca, 'FontSize', 12)
legend(lgd_txt)