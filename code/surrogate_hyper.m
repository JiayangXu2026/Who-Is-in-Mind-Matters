function PLV_s = surrogate_hyper(eegData,pernum,toi)
% Mean surrogate PLV from random permutations of adult trials within a dyad.
% Reconstructed because the historical surrogate_hyper function was absent.
% Random trial re-pairing is performed on whole epochs and fixed points are allowed.
n = size(eegData,1)/2;
nt = size(eegData,3);
assert(mod(size(eegData,1),2)==0 && nt>=2,'Invalid stacked EEG or trial count.');
numTime = size(eegData,2);
phase = zeros(2*n,numel(toi),nt);
for chan=1:2*n
    x = angle(hilbert(reshape(double(eegData(chan,:,:)),numTime,nt)));
    phase(chan,:,:) = x(toi,:);
end
% Precompute pairwise trial PLV; the selected pairings are then averaged.
pairPLV = zeros(n,n,nt,nt);
for t1=1:nt
    for t2=1:nt
        child = exp(1i*phase(1:n,:,t1)); adult=exp(1i*phase(n+1:2*n,:,t2));
        pairPLV(:,:,t1,t2) = abs(child*adult'/numel(toi));
    end
end
PLV_s = zeros(n,n);
for s=1:pernum
    order=randperm(nt);
    for t=1:nt
        PLV_s=PLV_s + pairPLV(:,:,t,order(t))/(nt*pernum);
    end
end
end
