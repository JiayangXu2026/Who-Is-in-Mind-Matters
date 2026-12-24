function IBD_result = calculate_IBD(plvmatrix,numchannel1,numchannel2,np)
% Proportion of retained interbrain connections.
% Original counting loop retained.
IBD_result = zeros(np,1);
for p = 1:np
    IBD = 0;
    for chan1 = 1:numchannel1
        for chan2 = 1:numchannel2
            if plvmatrix{p}(chan1,chan2)>0
                IBD = IBD+1;
            end
        end
    end
    IBD_result(p,1) = IBD/numchannel1/numchannel2;
end
end
