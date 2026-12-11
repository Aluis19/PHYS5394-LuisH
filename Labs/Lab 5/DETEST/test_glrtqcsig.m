%% Set 3 checks against the closed form and a signed injection
codeDir = fileparts(mfilename('fullpath'));
addpath(codeDir,fullfile(codeDir,'..','SIGNALS'));
Fs = 1024;
t = (0:2047)/Fs;
f = (0:1024)*Fs/2048;
psd = (f>=100 & f<=300).*(f-100).*(300-f)/10000 + 1;
coefs = [10,3,3];
q = crcbgenqcsig(t,1,coefs);
s = normsig4psd(q,Fs,psd,-3);
[T,z,qbar] = glrtqcsig(s(:),t(:),psd(:),coefs);
expected = innerprodpsd(s,q,Fs,psd)^2/innerprodpsd(q,q,Fs,psd);
assert(abs(T-expected)<1e-10 && abs(T-9)<1e-10 && abs(z+3)<1e-10);
assert(abs(innerprodpsd(qbar,qbar,Fs,psd)-1)<1e-10);
assert(glrtqcsig(zeros(size(t)),t,psd,coefs)==0);
fprintf('Set 3 checks passed: signed projection %.3f, GLRT %.3f.\n',z,T);
