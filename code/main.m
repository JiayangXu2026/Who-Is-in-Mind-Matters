function results = main(data_dir, mode, pernum)
% Main analysis for the Remote Partner-Belief Manipulation study.
% main('data')           : read participant-same.mat and participant-diff.mat.
% main('data','archive') : reproduce analysis using archived PLV matrices.
% main('data','files',10): quick input check with fewer permutations (test only).
% Conditions: same-room mother, same-room stranger, actual mother/believed
% mother, actual mother/believed stranger, actual stranger/believed mother,
% actual stranger/believed stranger. Child-actor/adult-observer only.

if nargin < 1, data_dir = 'data'; end
if nargin < 2, mode = 'files'; end
if nargin < 3, pernum = 1000; end
validateattributes(pernum,{'numeric'},{'scalar','integer','positive'});
numchannel = 26;
alpha = 0.05;
condition = {'Same_Mother','Same_Stranger','AM_BM','AM_BS','AS_BM','AS_BS'};
condition_code = {'11','21','111','121','211','221'};
frequency = {'Theta','Alpha'}; % 3-6 Hz; 6-9 Hz
channel = {'Fp1','Fp2','Fz','F3','F4','F7','F8','FC1','FC2','FC5','FC6', ...
    'Cz','C3','C4','CP1','CP2','CP5','CP6','Pz','P3','P4','P7','P8','Oz','O1','O2'};

%% 1. Observed PLV and surrogate PLV
switch mode
    case 'archive'
        [PLV, PLV_stemp, PLV_perm] = load_PLV(data_dir,numchannel);
        participant_id=cellstr(compose('S%03d',(1:size(PLV,1))'));
    case 'files'
        % Explicit settings from the supplied example scripts. Confirm the
        % historical sampling windows and seed before claiming replication.
        toi = 1:1000;
        toi_surrogate = 1:1000;
        rng(1); % example seed for a new analysis, not the historical seed
        [PLV, PLV_stemp, PLV_perm,participant_id] = calculate_PLV(data_dir,toi,toi_surrogate,pernum,numchannel,condition_code);
    otherwise
        error('Mode must be files or archive.');
end
pnum = size(PLV,1);

% Averaged surrogate baseline for the same actual partner, as in
% plvtest_all.m. Original odd condition groups [1,5,7] and [3,9,11]
% become [1,3,4] and [2,5,6] after selecting child-actor conditions.
PLV_s = cell(pnum,6,2);
for p = 1:pnum
    for fre = 1:2
        s1 = (PLV_stemp{p,1,fre}+PLV_stemp{p,3,fre}+PLV_stemp{p,4,fre})/3;
        s2 = (PLV_stemp{p,2,fre}+PLV_stemp{p,5,fre}+PLV_stemp{p,6,fre})/3;
        for con = [1 3 4], PLV_s{p,con,fre}=s1; end
        for con = [2 5 6], PLV_s{p,con,fre}=s2; end
    end
end

% A single example participant is sufficient to check data reading and PLV,
% but cannot be used for the group-level paired t-tests or cluster inference.
if pnum<2
    results=struct('participant_id',{participant_id},'condition',{condition},'condition_code',{condition_code}, ...
        'frequency',{frequency},'channel',{channel},'PLV',{PLV}, ...
        'PLV_stemp',{PLV_stemp},'PLV_s',{PLV_s});
    save(fullfile(data_dir,'analysis_results.mat'),'results');
    fprintf('One participant: observed and surrogate PLV saved; group tests skipped.\n');
    return;
end

%% 2. One-tailed paired t-test: observed PLV > surrogate PLV
plvmatrix = cell(6,2);
plvmatrix_per = cell(pnum,6,2);
p_value = cell(6,2);
t_value = cell(6,2);
h_value = cell(6,2);
for fre = 1:2
    for con = 1:6
        [h_value{con,fre},p_value{con,fre},t_value{con,fre}] = ...
            plvtest(PLV(:,con,fre),PLV_s(:,con,fre),alpha);
        for p = 1:pnum
            plvmatrix_per{p,con,fre} = PLV{p,con,fre}.*h_value{con,fre};
        end
        plvmatrix{con,fre} = mean(cat(3,plvmatrix_per{:,con,fre}),3);
    end
end

%% 3. Global network metrics: IBD and IBS
IBD = zeros(6,2);
IBS = nan(pnum,6,2);
minpixel = zeros(6,2);
for fre = 1:2
    IBD(:,fre) = calculate_IBD(plvmatrix(:,fre),numchannel,numchannel,6);
    [IBS(:,:,fre),N] = calculate_IBS(plvmatrix_per(:,:,fre),pnum,numchannel,numchannel,6);
    minpixel(:,fre) = N(:);
end

%% 4. Theta-band spatial cluster permutation test
% Believed mother: AM_BM AND AS_BM; actual mother: AM_BM AND AM_BS.
cluster = struct();
if isfile(fullfile(data_dir,'channel_xy.mat'))
    S = load(fullfile(data_dir,'channel_xy.mat'));
    if isfield(S,'adjacency')
        adjacency = logical(S.adjacency); % use exact archived adjacency if available
    else
        xy = S.channel_xy;
        tri = delaunay(xy(:,1),xy(:,2));
        adjacency = false(numchannel);
        for i = 1:size(tri,1)
            adjacency(tri(i,:),tri(i,:)) = true;
        end
        adjacency(1:numchannel+1:end) = false;
    end
    assert(isequal(size(adjacency),[numchannel,numchannel]) && ...
        isequal(adjacency,adjacency') && ~any(diag(adjacency)), ...
        'Invalid electrode adjacency.');
    [cluster.believed_mother,cluster.size_believed] = ...
        find_components(h_value{3,1} & h_value{5,1},adjacency);
    [cluster.actual_mother,cluster.size_actual] = ...
        find_components(h_value{3,1} & h_value{4,1},adjacency);

    % Maximal component size for each permutation of condition labels.
    if ~isempty(PLV_perm)
        pernum = size(PLV_perm{1,1},4);
        maxcomponent = zeros(pernum,2);
        for s = 1:pernum
            hp = cell(1,3);
            for con = 1:3
                PLV_temp = cell(pnum,1);
                for p = 1:pnum, PLV_temp{p}=PLV_perm{p,con}(:,:,1,s); end
                hp{con} = plvtest(PLV_temp,PLV_s(:,con+2,1),alpha);
            end
            [~,sz] = find_components(hp{1}&hp{3},adjacency);
            if ~isempty(sz), maxcomponent(s,1)=max(sz); end
            [~,sz] = find_components(hp{1}&hp{2},adjacency);
            if ~isempty(sz), maxcomponent(s,2)=max(sz); end
        end
        cluster.maxcomponent = maxcomponent;
        cluster.threshold = prctile(maxcomponent,95,1);
        cluster.p_believed = arrayfun(@(x) mean(maxcomponent(:,1)>=x),cluster.size_believed);
        cluster.p_actual = arrayfun(@(x) mean(maxcomponent(:,2)>=x),cluster.size_actual);
        cluster.significant_believed = cluster.size_believed>cluster.threshold(1);
        cluster.significant_actual = cluster.size_actual>cluster.threshold(2);
    else
        warning('No archived permutation PLV: cluster-level p-values omitted.');
    end
    % Individual IBS over largest believed-mother cluster in AM_BM.
    if ~isempty(cluster.believed_mother)
        edges = cluster.believed_mother{1};
        idx = sub2ind([numchannel,numchannel],edges(:,1),edges(:,2));
        cluster.IBS_believed = nan(pnum,1);
        for p = 1:pnum
            X = PLV{p,3,1}; cluster.IBS_believed(p)=mean(X(idx));
        end
    end
else
    warning('channel_xy.mat not supplied: spatial cluster analysis skipped.');
end

%% 5. Save results for statistical analysis in Jamovi
results = struct('participant_id',{participant_id},'condition',{condition},'condition_code',{condition_code}, ...
    'frequency',{frequency},'channel',{channel}, ...
    'PLV',{PLV},'PLV_stemp',{PLV_stemp},'PLV_s',{PLV_s}, ...
    'IBD',IBD,'IBS',IBS,'minpixel',minpixel,'plvmatrix',{plvmatrix}, ...
    'plvmatrix_per',{plvmatrix_per},'h_value',{h_value},'p_value',{p_value}, ...
    't_value',{t_value},'cluster',cluster);
save(fullfile(data_dir,'analysis_results.mat'),'results');
end


function [PLV,PLV_stemp,PLV_perm] = load_PLV(data_dir,n)
% Load the same archived matrices used by plvtest_all.m.
O=load(fullfile(data_dir,'plv_26channel_all_ori2.mat'),'plv_all');
S=load(fullfile(data_dir,'temp_ori.mat'),'PLV_stemp_theta','PLV_stemp_alpha');
pnum=size(O.plv_all,1); old=[1,3,5,7,9,11];
assert(size(S.PLV_stemp_theta,1)==pnum && size(S.PLV_stemp_alpha,1)==pnum, ...
    'Observed and surrogate participant counts differ.');
PLV=cell(pnum,6,2); PLV_stemp=PLV;
for p=1:pnum
    for con=1:6
        X=interbrain(O.plv_all{p,old(con)},n);
        PLV{p,con,1}=X(:,:,2); PLV{p,con,2}=X(:,:,3);
        PLV_stemp{p,con,1}=interbrain(S.PLV_stemp_theta{p,old(con)},n);
        PLV_stemp{p,con,2}=interbrain(S.PLV_stemp_alpha{p,old(con)},n);
    end
end
PLV_perm={};
f=fullfile(data_dir,'plv_26channel_all_surro3.mat');
if isfile(f)
    P=load(f,'plv_all');
    assert(isequal(size(P.plv_all),[pnum,4]),'Invalid permutation archive size.');
    PLV_perm=cell(pnum,4);
    for p=1:pnum
        for con=1:4
            X=interbrain(P.plv_all{p,con},n);
            PLV_perm{p,con}=X(:,:,2:3,:);
        end
    end
end
end


function [PLV,PLV_stemp,PLV_perm,participant_id] = calculate_PLV(data_dir,toi,toi_s,pernum,n,codes)
% Read the original paired MAT files. The same/diff files contain separate
% EEGdata variables indexed by condition and role (last digit 1 = child actor).
% Select only same 11,21 and remote 111,121,211,221, as in the manuscript.
same_files=dir(fullfile(data_dir,'*-same*.mat'));
diff_files=dir(fullfile(data_dir,'*-diff*.mat'));
same_tokens=regexpi({same_files.name},'^(.+)-same(?:\s*\(\d+\))?\.mat$','tokens','once');
diff_tokens=regexpi({diff_files.name},'^(.+)-diff(?:\s*\(\d+\))?\.mat$','tokens','once');
keep=~cellfun('isempty',same_tokens); same_files=same_files(keep); same_tokens=same_tokens(keep);
keep=~cellfun('isempty',diff_tokens); diff_files=diff_files(keep); diff_tokens=diff_tokens(keep);
participant_id=cellfun(@(x) x{1},same_tokens,'UniformOutput',false);
diff_ids=cellfun(@(x) x{1},diff_tokens,'UniformOutput',false);
assert(~isempty(participant_id),'No participant-same.mat files found.');
assert(numel(unique(participant_id))==numel(participant_id) && ...
    numel(unique(diff_ids))==numel(diff_ids),'Duplicate same/diff file for a participant.');
[matched,idx]=ismember(participant_id,diff_ids);
assert(all(matched) && numel(participant_id)==numel(diff_ids), ...
    'Each participant must have one matching same MAT and one diff MAT file.');
pnum=numel(participant_id);
PLV=cell(pnum,6,2); PLV_stemp=PLV; PLV_perm=cell(pnum,4);
for p=1:pnum
    S=load(fullfile(data_dir,same_files(p).name));
    D=load(fullfile(data_dir,diff_files(idx(p)).name));
    trial_plv=cell(4,2);
    for con=1:6
        if con<=2
            ca=read_condition(S,'same',codes{con});
        else
            ca=read_condition(D,'diff',codes{con});
        end
        for fre=1:2
            % Original main_plv.m uses band cells {2,1}=theta, {3,1}=alpha.
            if size(ca,1)>=3
                eegData=ca{fre+1,1};
            else
                assert(size(ca,2)>=3,'Condition %s has no theta/alpha cells.',codes{con});
                eegData=ca{1,fre+1};
            end
            % Original data has 30 channels per person; remove T7,T8,TP9,TP10.
            if size(eegData,1)==60
                chanindex=[1:14,17:20,23:30];
                eegData=eegData([chanindex,chanindex+30],:,:);
            end
            assert(size(eegData,1)==2*n && size(eegData,3)>=2, ...
                'Condition %s must have 60 or 52 stacked EEG channels and >=2 trials.',codes{con});
            assert(size(eegData,2)>=max([toi,toi_s]), ...
                'Condition %s does not contain the requested time samples.',codes{con});
            [plv,plv_single]=pn_eegPLV_hyper(eegData,toi);
            PLV{p,con,fre}=interbrain(plv,n);
            PLV_stemp{p,con,fre}=surrogate_hyper(eegData,pernum,toi_s);
            if con>=3 && pnum>=2, trial_plv{con-2,fre}=interbrain(plv_single,n); end
        end
    end
    if pnum<2, continue; end
    % Shuffle complete paired trials among the four remote conditions and
    % retain original trial counts. The same assignment is used across bands.
    % This generator is reconstructed because the historical code was absent.
    nt=cellfun(@(x) size(x,3),trial_plv);
    assert(all(nt(:,1)==nt(:,2)),'Trial counts differ between frequency bands.');
    bounds=[0;cumsum(nt(:,1))];
    pool={cat(3,trial_plv{:,1}),cat(3,trial_plv{:,2})};
    for con=1:4, PLV_perm{p,con}=zeros(n,n,2,pernum,'single'); end
    for s=1:pernum
        order=randperm(bounds(end));
        for con=1:4
            ix=order(bounds(con)+1:bounds(con+1));
            for fre=1:2
                PLV_perm{p,con}(:,:,fre,s)=single(mean(pool{fre}(:,:,ix),3));
            end
        end
    end
    fprintf('Participant %d/%d finished.\n',p,pnum);
end
end


function ca=read_condition(S,setting,code)
% Prefer the original EEGdata_sameXX / EEGdata_diffXXX variable names.
name=['EEGdata_' setting code];
if isfield(S,name)
    ca=S.(name);
else
    % Allow a different prefix only when a single cell variable ends in the
    % exact condition code (not the suffix of a longer numeric code).
    names=fieldnames(S);
    match=cellfun(@(q) ~isempty(regexp(q,['(?<!\d)' code '$'],'once')) && ...
        iscell(S.(q)),names);
    assert(nnz(match)==1,'Cannot uniquely identify EEG variable for condition %s.',code);
    ca=S.(names{find(match,1)});
end
assert(iscell(ca),'Condition %s must contain a cell array of filtered bands.',code);
end


function X = interbrain(X,n)
% Extract the child-to-adult block if a full PLV matrix is supplied.
if size(X,1)==2*n && size(X,2)==2*n
    X=X(1:n,n+1:2*n,:,:);
else
    assert(size(X,1)==n && size(X,2)==n,'Invalid PLV matrix dimensions.');
end
end


function [h,p,t] = plvtest(PLV,PLV_s,alpha)
% Same right-tailed paired t-test as the original edge-by-edge loop,
% vectorized across channel pairs to speed up the 1,000 permutations.
pnum=numel(PLV); sz=size(PLV{1});
X=zeros(pnum,prod(sz)); Y=X;
for p=1:pnum
    X(p,:)=PLV{p}(:)'; Y(p,:)=PLV_s{p}(:)';
end
[h,p,~,stats]=ttest(X,Y,'Tail','right','Alpha',alpha,'Dim',1);
h=reshape(h==1,sz); p=reshape(p,sz); t=reshape(stats.tstat,sz);
end
