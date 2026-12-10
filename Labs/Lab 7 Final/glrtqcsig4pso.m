function [F, R, S] = glrtqcsig4pso(X, P)
%GLRTQCSIG4PSO Negative squared matched-filter response in colored noise.
% Each row of X has three standardized chirp coordinates in [0,1].
% R contains the physical coefficients and S the PSD-unit-norm templates.
% Invalid rows return Inf fitness and NaN in the corresponding outputs.

    data = P.dataY(:).';
    time = P.dataX(:).';
    timeSquared = P.dataXSq(:).';
    timeCubed = P.dataXCb(:).';
    psd = P.psd(:).';

    valid = all(isfinite(X) & X >= 0 & X <= 1, 2);
    F = inf(size(X,1), 1);
    R = nan(size(X,1), 3);
    R(valid,:) = s2rv(X(valid,:), P);

    if nargout >= 3
        S = nan(size(X,1), numel(time));
    end

    for row = find(valid).'
        a = R(row,:);
        phaseCycles = a(1)*time + a(2)*timeSquared + a(3)*timeCubed;
        chirp = sin(2*pi*phaseCycles);
        if ~any(chirp)
            continue
        end

        template = normsig4psd(chirp, P.sampFreq, psd, 1);
        response = innerprodpsd(data, template, P.sampFreq, psd);
        F(row) = -response^2;

        if nargout >= 3
            S(row,:) = template;
        end
    end
end
