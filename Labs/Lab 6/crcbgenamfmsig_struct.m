function sigVec = crcbgenamfmsig_struct(dataX, snr, P)
% Generate an AM-FM sinusoid using a parameter structure.
% dataX contains the time samples in seconds.
% snr is the requested matched-filter SNR on a linear scale.

b  = P.fmModulationIndexRad;
f0 = P.carrierFrequencyHz;
f1 = P.modulationFrequencyHz;

amplitudeVec = cos(2*pi*f1*dataX);
phaseVec = 2*pi*f0*dataX + b*cos(2*pi*f1*dataX);
sigVec = amplitudeVec.*sin(phaseVec);
sigVec = snr*sigVec/norm(sigVec);
end