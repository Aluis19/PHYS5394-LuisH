%% ROC curves for a known positive DC shift
clear; clc;
rng(5394,'twister');
nRlz = 10000; nSmpls = 100;             % Match Mohanty's original demo
statNames = {'Mean','Median','Midrange'};
stats = @(x) [mean(x,2), median(x,2), (min(x,[],2)+max(x,[],2))/2];

% Equal noise variances across models. Rescaling the Gaussian data to
% unit variance gives the original Gaussian baseline shift of 0.10.
sigma = sqrt(1/12);
ampWGN = 0.10*sigma;
wgn = sigma*randn(nRlz,nSmpls);
wun = rand(nRlz,nSmpls)-0.5;

figure('Name','Lab 3.1 ROC'); tiledlayout(2,2);
for amplitude = [0.10,0.20]
    y0 = wun; y1 = wun + amplitude;
    nexttile;
    plotStatistics(stats(y0),stats(y1),statNames);
    hold on;
    % Ordered LR groups: Inf, 1, and 0. Each trial is in the union
    % of the two supports, so no observation has a 0/0 likelihood ratio.
    y = [y0; y1];
    lo = min(y,[],2); hi = max(y,[],2);
    inH0 = lo >= -0.5 & hi <= 0.5;
    inH1 = lo >= amplitude-0.5 & hi <= amplitude+0.5;
    score = double(inH1)-double(inH0);
    [pfa,pd] = empiricalROC(score(1:nRlz),score(nRlz+1:end));
    plot(pfa,pd,'ko--','DisplayName','Uniform LR (MC)');
    q = (1-amplitude)^nSmpls;
    plot([0,0,q,1],[0,1-q,1,1],'k:','LineWidth',1.6, ...
        'DisplayName','Uniform LR (exact)');
    title(sprintf('Uniform noise, A = %.2f, N = %d',amplitude,nSmpls));
    legend('Location','southeast');
    fprintf('WUN A=%.2f: exact P_D at zero P_FA = %.10f; overlap = %.3g\n', ...
        amplitude,1-q,q);
end

nexttile;
plotStatistics(stats(wgn),stats(wgn+ampWGN),statNames);
title('Gaussian baseline, A/\sigma = 0.10');
legend('Location','southeast');

% Match A/sigma as well as N across noise models.
nexttile;
plotStatistics(stats(wun),stats(wun+ampWGN),statNames);
q = (1-ampWGN)^nSmpls;
plot([0,0,q,1],[0,1-q,1,1],'k:','LineWidth',1.6, ...
    'DisplayName','Uniform LR (exact)');
title('Uniform noise, A/\sigma = 0.10');
legend('Location','southeast');

function plotStatistics(h0,h1,names)
hold on;
for j = 1:numel(names)
    [pfa,pd] = empiricalROC(h0(:,j),h1(:,j));
    plot(pfa,pd,'DisplayName',names{j});
end
plot([0,1],[0,1],':','Color',[.6,.6,.6],'HandleVisibility','off');
axis square; xlim([0 1]); ylim([0 1]); grid on;
xlabel('False alarm probability'); ylabel('Detection probability');
end

function [pfa,pd] = empiricalROC(h0,h1)
[sorted,idx] = sort([h0(:);h1(:)],'descend');
isH1 = idx > numel(h0);
falseAlarms = cumsum(~isH1); detections = cumsum(isH1);
% Keep the end of each score group, including a group of identical LR scores.
keep = [sorted(1:end-1) ~= sorted(2:end); true];
pfa = [0;falseAlarms(keep)/numel(h0)];
pd = [0;detections(keep)/numel(h1)];
end
