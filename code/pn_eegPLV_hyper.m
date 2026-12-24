function [plv, plv_single] = pn_eegPLV_hyper(eegData,toi)
% Compute phase-locking value (PLV) for band-filtered hyperscanning EEG.
% eegData: channels x samples x trials; child channels followed by adult.
% toi: samples used for PLV after Hilbert transformation.
% plv: channels x channels, averaged across trials.
% plv_single: channels x channels x trials.
%
% Original function by Praneeth Namburi (2009), modified by Yamin Li (2020/21).
% The original Hilbert phase, within-trial mean and across-trial averaging
% are retained. This release uses the same-frequency PLV only.

numChannels = size(eegData,1);
numTrials = size(eegData,3);
numTime = size(eegData,2);
filteredData_com = zeros(numChannels,numTime,numTrials);
for channelCount = 1:numChannels
    filteredData_com(channelCount,:,:) = angle(hilbert( ...
        reshape(double(eegData(channelCount,:,:)),numTime,numTrials)));
end
filteredData_com = filteredData_com(:,toi,:);
plv = zeros(numChannels,numChannels);
plv_single = zeros(numChannels,numChannels,numTrials);
for channelCount = 1:numChannels
    channelData = reshape(filteredData_com(channelCount,:,:),numel(toi),numTrials);
    for compareChannelCount = 1:numChannels
        compareChannelData = reshape(filteredData_com(compareChannelCount,:,:),numel(toi),numTrials);
        phasediff = channelData - compareChannelData;
        plv(channelCount,compareChannelCount) = sum(abs(mean(exp(1i*phasediff),1)))/numTrials;
        plv_single(channelCount,compareChannelCount,:) = abs(mean(exp(1i*phasediff),1));
    end
end
end
