

clearvars;

%% Analysis parameters

grad_cal=0;
hd_screen=0.3;
write_table_for_r=0;
g_temp=3; % Three metric components are used by downstream tables.
assert(g_temp == 3, 'This script expects three metric components.');

project_root = fileparts(mfilename('fullpath'));
addpath(fullfile(project_root, 'functions'));
data_root = getenv('GRADIENT_DATA_DIR');
if isempty(data_root)
    data_root = fullfile(project_root, 'data_local');
end
fd_tag = sprintf('fd%d', round(hd_screen * 100));
data_dir = [fullfile(project_root, 'results', fd_tag), filesep];
cache_file = fullfile(data_root, 'cache', fd_tag, 'gm.mat');
network_data = load(fullfile(data_root, 'network_labels.mat'), 'netindex1000');
netindex1000 = network_data.netindex1000(:);
Beh = readtable(fullfile(data_root, 'behavior.csv'));
structural = load(fullfile(data_root, 'structural_covariates.mat'), 'T');
assert(height(Beh) == height(structural.T), ...
'Behavioral and structural tables must have the same row count.');
% Input tables must already share the same verified participant order.
Beh = [Beh, structural.T];
assert(numel(netindex1000) == 1000, 'Expected 1000 network labels.');
brainspace_dir = getenv('BRAINSPACE_DIR');
if ~isempty(brainspace_dir), addpath(genpath(brainspace_dir)); end
npy_dir = getenv('NPY_MATLAB_DIR');
if ~isempty(npy_dir), addpath(genpath(npy_dir)); end

ensure_directory(fullfile(data_dir, 'gradient_imgs'));
ensure_directory(fullfile(data_dir, 'gradient_imgs_10per'));
ensure_directory(fullfile(data_dir, 'r_tables'));
ensure_directory(fullfile(data_dir, 'Figure'));
% Keep the caller's working directory unchanged.

%% Head-motion exclusion and covariates

% Retain participants meeting the motion threshold in both states.
Beh_hdr = Beh(Beh.rs_fdpower >= 0 & Beh.rs_fdpower  <= hd_screen &...
Beh.mv_fdpower>= 0 & Beh.mv_fdpower <= hd_screen, :);

id_oa=find(Beh_hdr.Age>60);id_ya=find(Beh_hdr.Age<30);
% Covariates: gender, income, BMI, education, and state-specific framewise displacement.
% Mean-impute income and BMI, preserving the original analysis.

Beh_hdr.income(isnan(Beh_hdr.income))=mean(Beh_hdr.income,"omitnan");
Beh_hdr.BMI(isnan(Beh_hdr.BMI))=mean(Beh_hdr.BMI,"omitnan");

cov_rs=[Beh_hdr.Gender, Beh_hdr.income, Beh_hdr.BMI,Beh_hdr.Edu, Beh_hdr.rs_fdpower];
cov_mv=[Beh_hdr.Gender, Beh_hdr.income, Beh_hdr.BMI,Beh_hdr.Edu, Beh_hdr.mv_fdpower];

subs=height(Beh_hdr);
assert(subs > 0, 'No participants survived head-motion filtering.');
rsID=[1:1:subs]';
mvID=[(subs+1):1:(2*subs)]';
ROIs=1000;
age_c=zeros(subs,1); age_c(id_oa)=2;age_c(id_ya)=1;
age_cc=age_c;age_cc(find(age_cc==0))=[];
age_m=union(id_ya,id_oa);

%% Functional connectivity loading and gradient estimation

% load rs- and mv- data
if grad_cal==1
    assert(exist('GradientMaps', 'class') == 8, 'Add BrainSpace to the MATLAB path.');
    assert(exist('readNPY', 'file') == 2, 'Add npy-matlab to the MATLAB path.');
    m_rs = cell(subs, 1);
    m_mv = cell(subs, 1);

    rs_path = [fullfile(data_root, 'fc', 'rest'), filesep];
    files_rs=dir([rs_path,'*.npy']);
    for i=1:height(Beh_hdr)
        validate_file_index(Beh_hdr.Order_rs(i), numel(files_rs));
        fc=readNPY([rs_path,files_rs(Beh_hdr.Order_rs(i)).name]);
        validate_fc(fc, ROIs);
        zfc=atanh(fc);
        zfc(isinf(zfc))=0;
        m_rs{i,1}=zfc;
    end

    mv_path = [fullfile(data_root, 'fc', 'movie'), filesep];
    files_mv=dir([mv_path,'*.npy']);
    for i=1:height(Beh_hdr)
        validate_file_index(Beh_hdr.Order_mv(i), numel(files_mv));
        fc=readNPY([mv_path,files_mv(Beh_hdr.Order_mv(i)).name]);
        validate_fc(fc, ROIs);
        zfc=atanh(fc);
        zfc(isinf(zfc))=0;
        m_mv{i,1}=zfc;
    end

    m=[m_rs;m_mv];

    % Preserve the original helper's 20% fraction despite its former name.
    meanFC = zeros(numel(m), 1);
    for i=1:length(m)
        meanFC(i,1) = mean_top_fraction_lower_tri(m{i}, 0.20);
    end
    clear m_rs m_mv fc fc_cal zfc Z Beh files_mv files_rs files

    sumMatrix = zeros(ROIs,ROIs);
    for i = rsID'
        sumMatrix = sumMatrix + m{i};
    end
    zfc_rs = sumMatrix / subs;

    sumMatrix = zeros(ROIs,ROIs);
    for i = mvID'
        sumMatrix = sumMatrix + m{i};
    end
    zfc_mv = sumMatrix / subs;

    ref_rs=GradientMaps('kernel','na','approach','dm','n_components',30);
    ref_rs=ref_rs.fit(zfc_rs);

    ref_mv=GradientMaps('kernel','na','approach','dm','n_components',30);
    ref_mv=ref_mv.fit(zfc_mv);

    plot_gradient_scatter3(ref_rs.gradients{1,1},[1,2,3],[1:7],netindex1000);
    plot_gradient_scatter3(ref_mv.gradients{1,1},[1,2,3],[1:7],netindex1000);
    % calculate gradient
    gm = GradientMaps('kernel','na','approach','dm','alignment','pa','n_components',30);
    gm_rs=gm.fit(m(1:subs),'niterations',100,'reference',ref_rs.gradients{1});
    gm_mv=gm.fit(m((subs+1):end),'niterations',100,'reference',ref_mv.gradients{1});

    save(fullfile(data_dir, 'gm.mat'), 'gm_rs', 'gm_mv', '-v7.3', '-nocompression');
    save(fullfile(data_dir, 'meanFC.mat'), 'meanFC');

else
    cached = load(cache_file, 'gm_rs', 'gm_mv');
    gm_rs = cached.gm_rs;
    gm_mv = cached.gm_mv;
end
assert(numel(gm_rs.aligned) == subs && numel(gm_mv.aligned) == subs, ...
'Gradient cache must match the filtered participant count and order.');
for subject = 1:subs
    assert(size(gm_rs.aligned{subject},1) == ROIs && ...
    size(gm_mv.aligned{subject},1) == ROIs, 'Unexpected ROI count in cache.');
    assert(size(gm_rs.aligned{subject},2) >= 10 && ...
    size(gm_mv.aligned{subject},2) >= 10, 'At least 10 gradients are required.');
end

%% Group-average gradients for each state

% Integrate the gradients for each state
% rs
grad.rs=zeros(1000,10);
for j=1:subs
    grad.rs=grad.rs+gm_rs.aligned{j}(:,1:10);
end
grad.rs=grad.rs./subs;
grad.rs(:,1)=-grad.rs(:,1)
grad.rs(:,3)=-grad.rs(:,3)

% mv
grad.mv=zeros(1000,10);
for j=1:subs
    grad.mv=grad.mv+gm_mv.aligned{j}(:,1:10);
end
grad.mv=grad.mv./subs;
grad.mv(:,1)=-grad.mv(:,1)
grad.mv(:,3)=-grad.mv(:,3)

%% Relative gradient eigenvalues

% Relative eigenvalue weights for resting-state gradients.
lambda.rs=zeros(numel(gm_rs.lambda{1}),1);
for j=1:subs
    lambda.rs=lambda.rs+gm_rs.lambda{j}(:);
end
lambda.rs=lambda.rs(:,1)./subs;

% Relative eigenvalue weights for movie-watching gradients.
lambda.mv=zeros(numel(gm_mv.lambda{1}),1);
for j=1:subs
    lambda.mv=lambda.mv+gm_mv.lambda{j}(:);
end
lambda.mv=lambda.mv(:,1)./subs;

figure

plot(100*lambda.rs./sum(lambda.rs),'o-','LineWidth',2,'MarkerSize',5,Color="#759DDB");
hold on
plot(100*lambda.mv./sum(lambda.mv),'o-','LineWidth',2,'MarkerSize',5,Color="#ECA47C");
xlabel('Gradient number');
ylabel('Relative eigenvalue weight (%)');
legend('resting-state','movie-watching')
hold off

%% Gradient visualization and cross-state correlations

% scatter plot
plot_gradient_scatter3(grad.rs,[1,2,3],[1:7],netindex1000);
plot_gradient_scatter3(grad.mv,[1,2,3],[1:7],netindex1000);

A=[grad.rs(:,1:3),netindex1000];
f_temp=fullfile(data_dir, 'Figure', 'rs_gradient_3d_plot.mat');
if write_table_for_r==1, save(f_temp,'A'); end

A=[grad.mv(:,1:3),netindex1000];
f_temp=fullfile(data_dir, 'Figure', 'mv_gradient_3d_plot.mat');
if write_table_for_r==1, save(f_temp,'A'); end

% correlation between 2 state
r = zeros(10); p = zeros(10);
figure;
for i=1:10
    for j=1:10
        [r(i,j),p(i,j)]=corr(grad.rs(:,i),grad.mv(:,j));
    end
end
imagesc(abs(r))
colormap('summer')
xlabel('Movie-watching gradient')
ylabel('Resting-state gradient')
title('Correlation between 2 states')
colorbar

f_temp=fullfile(data_dir, 'Figure', 'rs_mv_correlation.mat');
if write_table_for_r==1, save(f_temp,'r'); end

%% average gradient distribution for histogram
T_grad_his=gradient_histogram_table(gm_rs,gm_mv,Beh_hdr,netindex1000);

if write_table_for_r==1
    writetable(T_grad_his,[fullfile(data_dir,'r_tables'),filesep,'T_grad_his_3060',num2str(hd_screen*100),'.csv']);
end

[~,p,st]=kstest2(T_grad_his.g1_rs(1:1000),T_grad_his.g1_rs(1001:end));
[~,p,st]=kstest2(T_grad_his.g2_rs(1:1000),T_grad_his.g2_rs(1001:end));
[~,p,st]=kstest2(T_grad_his.g3_rs(1:1000),T_grad_his.g3_rs(1001:end));

[~,p,st]=kstest2(T_grad_his.g1_mv(1:1000),T_grad_his.g1_mv(1001:end));
[~,p,st]=kstest2(T_grad_his.g2_mv(1:1000),T_grad_his.g2_mv(1001:end));
[~,p,st]=kstest2(T_grad_his.g3_mv(1:1000),T_grad_his.g3_mv(1001:end));

%% Gradient metrics and behavioral correlations

rs = struct('range',zeros(subs,g_temp),'exp',zeros(subs,g_temp),'std',zeros(subs,g_temp));
mv = rs;
for j=1:subs
    for g=1:g_temp
        rs.range(j,g)=max(gm_rs.aligned{j}(:,g))-min(gm_rs.aligned{j}(:,g));
        rs.exp(j,g)=gm_rs.lambda{j}(g)./sum(gm_rs.lambda{j});
        rs.std(j,g)=std(gm_rs.aligned{j}(:,g));

        mv.range(j,g)=max(gm_mv.aligned{j}(:,g))-min(gm_mv.aligned{j}(:,g));
        mv.exp(j,g)=gm_mv.lambda{j}(g)./sum(gm_mv.lambda{j});
        mv.std(j,g)=std(gm_mv.aligned{j}(:,g));
    end;

end

varNames = {'rs_exp','mv_exp','rs_range','mv_range','rs_std','mv_std'};
grad_r = table('Size',[g_temp,6],'VariableTypes',{'double','double','double','double','double','double'},'VariableNames',varNames);
grad_p =grad_r;

beh=Beh_hdr.Priming ;
beh_ind=find(~isnan(beh) & beh~=9999);

x=0;

for i=1:g_temp
    [grad_r.rs_exp(i),grad_p.rs_exp(i)]=partialcorr(rs.exp(beh_ind,i),beh(beh_ind),[cov_rs(beh_ind,1:end-x),Beh_hdr.Age(beh_ind)], 'Rows', 'complete');
    [grad_r.mv_exp(i),grad_p.mv_exp(i)]=partialcorr(mv.exp(beh_ind,i),beh(beh_ind),[cov_mv(beh_ind,1:end-x),Beh_hdr.Age(beh_ind)], 'Rows', 'complete');

    [grad_r.rs_range(i),grad_p.rs_range(i)]=partialcorr(rs.range(beh_ind,i),beh(beh_ind),[cov_rs(beh_ind,1:end-x),Beh_hdr.Age(beh_ind)], 'Rows', 'complete');
    [grad_r.mv_range(i),grad_p.mv_range(i)]=partialcorr(mv.range(beh_ind,i),beh(beh_ind),[cov_mv(beh_ind,1:end-x),Beh_hdr.Age(beh_ind)], 'Rows', 'complete');

    [grad_r.rs_std(i),grad_p.rs_std(i)]=partialcorr(rs.std(beh_ind,i),beh(beh_ind),[cov_rs(beh_ind,1:end-x),Beh_hdr.Age(beh_ind)], 'Rows', 'complete');
    [grad_r.mv_std(i),grad_p.mv_std(i)]=partialcorr(mv.std(beh_ind,i),beh(beh_ind),[cov_mv(beh_ind,1:end-x),Beh_hdr.Age(beh_ind)], 'Rows', 'complete');

end

T_rp=correlation_plot_table(grad_r,grad_p);
if write_table_for_r==1
    writetable(T_rp,fullfile(data_dir, 'r_tables', ['index_Priming_corr_', fd_tag, '.csv']));
end

%% Export network-level gradient distributions

grads=[grad.rs;grad.rs;grad.mv;grad.mv];
grads(:,11)=[ones(2*ROIs,1);2*ones(2*ROIs,1)];
grads(:,12)=[netindex1000;repmat(8,ROIs,1); netindex1000;repmat(8,ROIs,1)];
T_grads=array2table(grads);
T_grads.Properties.VariableNames={'G1','G2','G3','G4','G5','G6','G7','G8','G9','G10','group','net'};
if write_table_for_r==1
    writetable(T_grads,[fullfile(data_dir,'r_tables'),filesep,'R_grad_boxplot',num2str(hd_screen*100),'.csv']);
end

%% Prepare tables for generalized additive models

% Build a long-format table for downstream GAM analyses.

Beh_r=[Beh_hdr;Beh_hdr];
Beh_r.group=[repmat(1,subs,1);repmat(2,subs,1)];

varNames={'G1_exp','G2_exp','G3_exp',...
'G1_range','G2_range','G3_range',...
'G1_std','G2_std','G3_std'
};

varType = cell(length(varNames), 1);
for i = 1:length(varNames)
    varType{i} = 'double';
end

T_temp= table('Size',[2*subs,length(varNames)],'VariableTypes',varType,'VariableNames',varNames);
exp_temp = zeros(2*subs,g_temp);
range_temp = zeros(2*subs,g_temp);
std_temp = zeros(2*subs,g_temp);
for i=1:g_temp
    exp_temp(:,i)=[rs.exp(:,i);mv.exp(:,i)];
    range_temp(:,i)=[rs.range(:,i);mv.range(:,i)];
    std_temp(:,i)=[rs.std(:,i);mv.std(:,i)];

end
ind_temp=double([exp_temp range_temp std_temp]);

T_temp = array2table(ind_temp);
T_temp.Properties.VariableNames = varNames;
Beh_r=[Beh_r T_temp];
Beh_r.fdpower=[Beh_r.rs_fdpower(1:subs);Beh_r.mv_fdpower(1:subs)];

Beh_r.age_c=[age_c; age_c];
load(fullfile(data_root, 'auxiliary', ['pc_', fd_tag, '.mat']), 'pc_rs', 'pc_mv');
assert(numel(pc_rs) == subs && numel(pc_mv) == subs, 'Participation coefficients must match the filtered participant order.');
pc_rs = pc_rs(:); pc_mv = pc_mv(:);
T_pc=array2table([pc_rs;pc_mv],"VariableNames",{'PC'});
Beh_r=[Beh_r T_pc];

state_diff=[rs.range-mv.range,rs.std-mv.std];
T_state_diff=array2table([state_diff;state_diff],"VariableNames",{'D1_range','D2_range','D3_range','D1_std','D2_std','D3_std'});

Beh_r=[Beh_r T_state_diff];
load(fullfile(data_root, 'auxiliary', ['seg_', fd_tag, '.mat']), 'Seg_rs', 'Seg_mv');
assert(numel(Seg_rs) == subs && numel(Seg_mv) == subs, 'Segregation metrics must match the filtered participant order.');
Seg_rs = Seg_rs(:); Seg_mv = Seg_mv(:);
T_seg=array2table([Seg_rs;Seg_mv],'VariableNames',{'Seg'});
Beh_r=[Beh_r T_seg];
if ~exist('meanFC', 'var')
    mean_fc_data = load(fullfile(data_root, 'auxiliary', ['meanFC_', fd_tag, '.mat']), 'meanFC');
    meanFC = mean_fc_data.meanFC;
end
assert(numel(meanFC) == 2*subs, 'Mean FC must be ordered as rest followed by movie.');
meanFC = meanFC(:);
Beh_r.meanFC=meanFC;

if write_table_for_r==1
    writetable(Beh_r,[fullfile(data_dir,'r_tables'),filesep,'R_GAM_Beh_',num2str(hd_screen*100),'.csv']);
end

%% Gradient associations with participation coefficients
clear grad_r grad_p
varNames = {'rs_range','mv_range','rs_std','mv_std'};
grad_r = table('Size',[g_temp,4],'VariableTypes',{'double','double','double','double'},'VariableNames',varNames);
grad_p =grad_r;

for i=1:g_temp
    [grad_r.rs_range(i),grad_p.rs_range(i)]=partialcorr(rs.range(:,i),pc_rs(:,1),[cov_rs,Beh_hdr.Age], 'Rows', 'complete');
    [grad_r.mv_range(i),grad_p.mv_range(i)]=partialcorr(mv.range(:,i),pc_mv(:,1),[cov_mv,Beh_hdr.Age], 'Rows', 'complete');

    [grad_r.rs_std(i),grad_p.rs_std(i)]=partialcorr(rs.std(:,i),pc_rs(:,1),[cov_rs,Beh_hdr.Age], 'Rows', 'complete');
    [grad_r.mv_std(i),grad_p.mv_std(i)]=partialcorr(mv.std(:,i),pc_mv(:,1),[cov_mv,Beh_hdr.Age], 'Rows', 'complete');
end

A=[table2array(grad_r)]';B=[table2array(grad_p)]';
T_pc_g=[A(1,:);A(3,:);B(1,:);B(3,:);A(2,:);A(4,:);B(2,:);B(4,:)];
if write_table_for_r==1
    save(fullfile(data_dir, 'r_tables', 'T_pc_g_TIV_Removed.mat'),'T_pc_g')
end

%% Gradient associations with segregation
clear grad_r grad_p
varNames = {'rs_range','mv_range','rs_std','mv_std'};
grad_r = table('Size',[g_temp,4],'VariableTypes',{'double','double','double','double'},'VariableNames',varNames);
grad_p =grad_r;

for i=1:g_temp
    [grad_r.rs_range(i),grad_p.rs_range(i)]=partialcorr(rs.range(:,i),Seg_rs,[cov_rs,Beh_hdr.Age], 'Rows', 'complete');
    [grad_r.mv_range(i),grad_p.mv_range(i)]=partialcorr(mv.range(:,i),Seg_mv,[cov_mv,Beh_hdr.Age], 'Rows', 'complete');

    [grad_r.rs_std(i),grad_p.rs_std(i)]=partialcorr(rs.std(:,i),Seg_rs,[cov_rs,Beh_hdr.Age], 'Rows', 'complete');
    [grad_r.mv_std(i),grad_p.mv_std(i)]=partialcorr(mv.std(:,i),Seg_mv,[cov_mv,Beh_hdr.Age], 'Rows', 'complete');

end

A=[table2array(grad_r)]';B=[table2array(grad_p)]';
T_seg_g=[A(1,:);A(3,:);B(1,:);B(3,:);A(2,:);A(4,:);B(2,:);B(4,:)];
if write_table_for_r==1
    save(fullfile(data_dir, 'r_tables', 'T_seg_g_TIV_Removed.mat'),'T_seg_g')
end

cov_rs=[Beh_hdr.Gender,Beh_hdr.BMI, Beh_hdr.rs_fdpower, Beh_hdr.income,Beh_hdr.Edu];
cov_mv=[Beh_hdr.Gender,Beh_hdr.BMI, Beh_hdr.mv_fdpower, Beh_hdr.income,Beh_hdr.Edu];
clear grad_r grad_p
varNames = {'rs_range','mv_range','rs_std','mv_std'};
grad_r = table('Size',[g_temp,4],'VariableTypes',{'double','double','double','double'},'VariableNames',varNames);
grad_p =grad_r;

for i=1:g_temp
    [grad_r.rs_range(i),grad_p.rs_range(i)]=partialcorr(rs.range(:,i),Beh_hdr.Age,cov_rs(:,:), 'Rows', 'complete');
    [grad_r.mv_range(i),grad_p.mv_range(i)]=partialcorr(mv.range(:,i),Beh_hdr.Age,cov_mv(:,:), 'Rows', 'complete');

    [grad_r.rs_std(i),grad_p.rs_std(i)]=partialcorr(rs.std(:,i),Beh_hdr.Age,cov_rs(:,:), 'Rows', 'complete');
    [grad_r.mv_std(i),grad_p.mv_std(i)]=partialcorr(mv.std(:,i),Beh_hdr.Age,cov_mv(:,:), 'Rows', 'complete');
end


A=[table2array(grad_r)]';B=(reshape(bh_fdr(reshape(table2array(grad_p),[],1)),g_temp,4))';
T_age_g=[A(1,:);A(3,:);B(1,:);B(3,:);A(2,:);A(4,:);B(2,:);B(4,:)];
if write_table_for_r==1
    save(fullfile(data_dir, 'r_tables', 'T_age_g_notiv.mat'),'T_age_g')
end

cov_rs=[Beh_hdr.Gender,Beh_hdr.BMI,Beh_hdr.Age, Beh_hdr.rs_fdpower];
cov_mv=[Beh_hdr.Gender,Beh_hdr.BMI,Beh_hdr.Age, Beh_hdr.mv_fdpower];
%% Additional behavioral associations
tasks={'Age','Cattle','Priming','Recog','Recall'};
% Behavioral columns are selected by name, not table position.

for k=2:length(tasks)
    clear grad_r grad_p
    varNames = {'rs_range','mv_range','rs_std','mv_std','d_range','d_std'};
    grad_r = table('Size',[g_temp,6],'VariableTypes',{'double','double','double','double','double','double'},'VariableNames',varNames);
    grad_p =grad_r;
    beh=Beh_hdr.(tasks{k});
    beh_ind=find(~isnan(beh) & beh~=9999);
    for i=1:g_temp
        [grad_r.rs_range(i),grad_p.rs_range(i)]=partialcorr(rs.range(beh_ind,i),beh(beh_ind),[cov_rs(beh_ind,1:end)] , 'Rows', 'complete');
        [grad_r.mv_range(i),grad_p.mv_range(i)]=partialcorr(mv.range(beh_ind,i),beh(beh_ind),[cov_mv(beh_ind,1:end)], 'Rows', 'complete');
        [grad_r.d_range(i),grad_p.d_range(i)]=partialcorr(state_diff(beh_ind,i),beh(beh_ind),[cov_mv(beh_ind,1:end-1)] , 'Rows', 'complete');

        [grad_r.rs_std(i),grad_p.rs_std(i)]=partialcorr(rs.std(beh_ind,i),beh(beh_ind),[cov_rs(beh_ind,1:end)], 'Rows', 'complete');
        [grad_r.mv_std(i),grad_p.mv_std(i)]=partialcorr(mv.std(beh_ind,i),beh(beh_ind),[cov_mv(beh_ind,1:end) ], 'Rows', 'complete');
        [grad_r.d_std(i),grad_p.d_std(i)]=partialcorr(state_diff(beh_ind,i+3),beh(beh_ind),[cov_mv(beh_ind,1:end-1)] , 'Rows', 'complete');

    end
    A=[table2array(grad_r)]';B=(reshape(bh_fdr(reshape(table2array(grad_p),[],1)),g_temp,6))';
    T_beh_g=[A(1,:);A(3,:);B(1,:);B(3,:);A(2,:);A(4,:);B(2,:);B(4,:);A(5,:);A(6,:);B(5,:);B(6,:)];

    record=0;
    if record==1
        T_record_g=[rs.std(beh_ind,1:3),rs.range(beh_ind,1:3),mv.std(beh_ind,1:3),mv.range(beh_ind,1:3),...
        state_diff(beh_ind,4:6),state_diff(beh_ind,1:3),beh(beh_ind)];
        save([fullfile(data_dir,'r_tables'),filesep,'T_',tasks{k},'_g_scatter_v2_age_controlled.mat'],'T_record_g');
        save([fullfile(data_dir,'r_tables'),filesep,'T_',tasks{k},'_g_v2_age_controlled.mat'],'T_beh_g');
    end
end

%% Network-level gradient scores
A=zeros(subs,3,7); B=A; p=zeros(3,7); t=p; C=cell(3,1);
for i=1:subs
    for ii=1:3
        for iii=1:7
            A(i,ii,iii)= mean(gm_rs.aligned{i}(find(netindex1000==iii),ii));
            B(i,ii,iii)= mean(gm_mv.aligned{i}(find(netindex1000==iii),ii));
        end
    end
end

for i=1:3
    for ii=1:7
        [~,p(i,ii),~,stats]=ttest(A(:,i,ii),B(:,i,ii));
        t(i,ii)=stats.tstat;
        temp_mean_a=mean(A(:,i,ii));
        temp_mean_b=mean(B(:,i,ii));

        C{i}(ii,:)=[temp_mean_a,temp_mean_b];
    end
end
p_bonferroni = min(p .* numel(p), 1);
C{1}=-C{1};C{2}=-C{2};
Network={'VIS','SMN','DAN','VAN','LIM','FPN','DMN'}';
for i=1:3
    RS=C{i}(:,1);MV=C{i}(:,2);
    T_temp=table(Network,RS,MV);

    if write_table_for_r==1
        writetable(T_temp,fullfile(data_dir,'r_tables',sprintf('T_network_mean_g%d.csv',i)));
    end
end

%% Age and participation coefficients
T_age_pc=[Beh_hdr.Age,pc_rs(:,end),pc_mv(:,end)];
if write_table_for_r==1
    save(fullfile(data_dir,'r_tables','T_age_pc.mat'),'T_age_pc');
end

%% Age and segregation
T_age_ss=[Beh_hdr.Age,Seg_rs(:,end),Seg_mv(:,end)];
[r,p]=corr(Beh_hdr.Age,Seg_rs(:,end));
[r,p]=corr(Beh_hdr.Age,Seg_mv(:,end));
if write_table_for_r==1
    save(fullfile(data_dir,'r_tables','T_age_ss.mat'),'T_age_ss');
end

%% State differences and cognitive associations

varNames = {'D_range','D_std'};
grad_r = table('Size',[g_temp,2],'VariableTypes',{'double','double'},'VariableNames',varNames);
grad_p =grad_r;

beh=Beh_hdr.Cattle;
beh_ind=find(~isnan(beh) & beh~=9999);

covv=[Beh_hdr.Gender, Beh_hdr.BMI, Beh_hdr.TIV,mean([Beh_hdr.rs_fdpower,Beh_hdr.mv_fdpower],2),Beh_hdr.Age];

for i=1:g_temp
    [grad_r.D_range(i),grad_p.D_range(i)]=partialcorr(state_diff(beh_ind,i),beh(beh_ind),[covv(beh_ind,1:end)], 'Rows', 'complete');
    [grad_r.D_std(i),grad_p.D_std(i)]    =partialcorr(state_diff(beh_ind,i+3),beh(beh_ind),[covv(beh_ind,1:end)], 'Rows', 'complete');

end
