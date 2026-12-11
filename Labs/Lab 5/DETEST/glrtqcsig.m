function [statistic, projection, template] = glrtqcsig(y,timeVec,psdPosFreq,coefs)
%GLRTQCSIG Return 2*log(Lambda) for an unknown signed chirp amplitude.
% PSD values are two-sided, sampled at the nonnegative DFT frequencies.
% Add the companion SIGNALS folder to the MATLAB path before calling.
validateattributes(y,{'numeric'},{'vector','real','finite'});
validateattributes(timeVec,{'numeric'},{'vector','real','finite','numel',numel(y)});
validateattributes(coefs,{'numeric'},{'vector','real','finite','numel',3});
validateattributes(psdPosFreq,{'numeric'}, ...
    {'vector','real','finite','positive','numel',floor(numel(y)/2)+1});
y = double(y(:).');
timeVec = double(timeVec(:).');
psdPosFreq = double(psdPosFreq(:).');
dt = diff(timeVec);
if isempty(dt) || dt(1) <= 0 || any(abs(dt-dt(1)) > 1e-8*dt(1))
    error('Time samples must be uniformly spaced and strictly increasing.');
end
sampFreq = 1/dt(1);
chirp = crcbgenqcsig(timeVec,1,coefs);
if any(~isfinite(chirp))
    error('The chirp has zero or invalid norm at these sample times.');
end
template = normsig4psd(chirp,sampFreq,psdPosFreq,1);
projection = innerprodpsd(y,template,sampFreq,psdPosFreq);
statistic = projection^2;
end
