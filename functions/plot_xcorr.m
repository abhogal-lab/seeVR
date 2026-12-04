function [lags, xc, lagOpt, vec2_shifted] = plot_xcorr(vec1, vec2, maxLag)
% -------------------------------------------------------------------------
% Visualizes cross-correlation & delay between two 1D signals.
%
% No cropping is applied: the full input vectors are used, even if they
% have different lengths.
%
% Preprocessing:
%   - Each signal is mean-removed and z-scored globally.
%   - xcorr is computed with 'none' scaling (but inputs are standardized).
%
% Optional:
%   maxLag (samples) limits the lag search window, default = min(N1,N2)/4.
%
% Subplots:
%   1) Cross-correlation + peak lag
%   2) Original signals + aligned (shifted) vec2
%   3) Normalized vectors including original + aligned, with delay annotated
%
% Colors are consistent across all subplots:
%   vec1          = BLUE
%   vec2 original = RED dashed
%   vec2 aligned  = GREEN
% -------------------------------------------------------------------------

%% Prep
vec1 = vec1(:);
vec2 = vec2(:);

N1 = numel(vec1);
N2 = numel(vec2);

% --- Preprocess for xcorr: remove mean and z-score globally ---
v1 = vec1 - mean(vec1);
v2 = vec2 - mean(vec2);

s1 = std(v1); if s1 == 0, s1 = 1; end
s2 = std(v2); if s2 == 0, s2 = 1; end

v1 = v1 ./ s1;
v2 = v2 ./ s2;

% --- Choose maxLag if not provided ---
if nargin < 3 || isempty(maxLag)
    maxLag = floor(min(N1, N2) / 4);   % default: +/- 25% of shortest length
end
maxLag = max(1, min(maxLag, max(N1, N2)-1));

% --- Cross-correlation (no cropping, standardized signals) ---
[xc, lags] = xcorr(v1, v2, maxLag, 'none');

% Optimal lag
[~,idx] = max(xc);
lagOpt  = lags(idx);

% Shift vec2 for alignment (on original, unscaled signal)
vec2_shifted = circshift(vec2, lagOpt);

% Delay text
if lagOpt > 0
    delayText = sprintf('vec2 lags vec1 by %d samples', lagOpt);
elseif lagOpt < 0
    delayText = sprintf('vec2 leads vec1 by %d samples', abs(lagOpt));
else
    delayText = 'No delay';
end

%% ================= FIGURE & PLOTS ==========================
figure('Units','normalized','Position',[0.1 0.15 0.1 0.75]);

%% ================= SUBPLOT 1 : XCORR ======================
ax1 = subplot(3,1,1);
plot(lags, xc, 'k', 'LineWidth', 1.5);  % black for correlation
hold on;
xline(0,'k:');                          % reference at zero lag
xline(lagOpt,'r--','LineWidth',1.5);
yline(0,'k-');
grid on;
title(sprintf('Cross-Correlation (Peak Lag = %d)', lagOpt));
xlabel('Lag (samples)');
ylabel('XCorr (arb)');

%% ================= SUBPLOT 2 : SIGNALS + ALIGNMENT ========
ax2 = subplot(3,1,2); hold on;
h1 = plot(vec1,'b','LineWidth',1.5);
h2 = plot(vec2,'r--','LineWidth',1.2);
h3 = plot(vec2_shifted,'g','LineWidth',1.5);
grid on;
title('Original + Aligned Signals');
legend([h1 h2 h3],{'vec1','vec2 original','vec2 aligned'},'Location','best');
xlabel('Sample Index'); ylabel('Amplitude');

%% ================= SUBPLOT 3 : NORMALIZED + DELAY ARROW ===
ax3 = subplot(3,1,3); hold on;

% Normalization (z-score, same as for xcorr)
vec1n  = v1;
vec2n  = v2;
vec2sn = (vec2_shifted - mean(vec2_shifted)) ./ max(std(vec2_shifted),eps);

h4 = plot(vec1n,'b','LineWidth',1.5);
h5 = plot(vec2n,'r--','LineWidth',1.2);
h6 = plot(vec2sn,'g','LineWidth',1.5);

grid on;
title(['Normalized Overlay + Delay:  ', delayText]);
legend([h4 h5 h6],{'vec1 norm','vec2 original norm','vec2 aligned norm'},...
    'Location','best');
xlabel('Sample Index'); ylabel('Normalized Amplitude');


% If you want, you can link x-axes:
% linkaxes([ax1 ax2 ax3],'x');

end
