function [IBS,minpixel] = calculate_IBS(plvmatrix_per,np,numchannel1,numchannel2,c)
% Mean PLV of the N strongest retained connections per participant/condition.
% Original positive-edge selection and ranking logic retained.
% c=6: same-room conditions 1:2 and remote conditions 3:6.
IBS_temp = cell(np,c);
len = zeros(np,c);
for p = 1:np
    for con = 1:c
        temp = [];
        for chan1 = 1:numchannel1
            for chan2 = 1:numchannel2
                if plvmatrix_per{p,con}(chan1,chan2)>0
                    temp = [temp plvmatrix_per{p,con}(chan1,chan2)]; %#ok<AGROW>
                end
            end
        end
        IBS_temp{p,con} = temp;
        len(p,con) = length(temp);
    end
end

% Same-room comparison and remote 2 x 2 design use separate common N.
assert(c==6,'Expected six child-actor conditions.');
minpixel = zeros(1,c);
minpixel(1:2) = min(len(1,1:2));
minpixel(3:6) = min(len(1,3:6));
IBS = nan(np,c);
for p = 1:np
    for con = 1:c
        matrix = IBS_temp{p,con};
        if minpixel(con)>0
            assert(numel(matrix)>=minpixel(con),'Insufficient retained PLV values.');
            matrix = sort(matrix,'descend');
            IBS(p,con) = mean(matrix(1:minpixel(con)));
        end
    end
end
end
