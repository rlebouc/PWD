close all;
clear all;


%% Set files
data = readtable('PWD/Analyse Tractotron/Results/probability.txt','FileType','text');


%% Set groups
amusia = 1:21;
pwd = 22:37;
ctrl = 38:74;

ntests = 86; % multipl comparisons

%% Additionnal info

% get patients lesion size
lesionSize_amusia = [23603,58384,48149,11553,6901,15117,11032,6463,343851,119063,196709,7515,40526,103813,44835,54494,55922,116973,21115,6116,87357];
lesionSize_pwd    = [71118,18412,53448,175408,103813,30528,68572,177832,6099,22766,15706,28660,89568,48152,44528,18768];
lesionSize_ctrl   = [54359,45214,3140,817,71363,83771,1968,69279,31390,2497,10977,16456,52129,2550,56768,1693,44427,7619,32180,16286,6843,11696,19469,0,223015,55937,72039,130697,26121,16939,43607,2336,1763,47975,11115,12067,1954];
lesionSize        = [lesionSize_amusia,lesionSize_pwd,lesionSize_ctrl];


%% Analyses

% complete data with combined arcuate fasciculus data

X = [21 23 25; % AF Left post, long and ant segments
     22 24 26]; % AF Right post, long and ant segments
 
varname = {'AF_L','AF_R'};

 for i = 1:size(X,1)
    x    = max([data{:,X(i,1)},data{:,X(i,2)},data{:,X(i,3)}],[],2);    
    data = [ data , table(x,'VariableNames',{varname{i}})];
 end

 
 
        
X = {[2 4 9];... % left AR * IAP HG * left HG
     [9 17 5];...% left HG * IAP pSTG * left pSTG 
     [5 15 11];...% left pSTG * left MdLF * left PT
     [3 4 10];... % right AR * IAP HG * right HG
     [10 17 6];...% right HG * IAP pSTG * right pSTG 
     [6 16 12];...% right pSTG *right MdLF * PT
     }; 
 
 varname = {'connectivity_to_HG_L',...% AR+IAP-HG+HG
            'connectivity_to_pSTG_L',...% IAP-pSTG+pSTG
            'connectivity_pSTG_PT_L',...% pSTG+MdLF+PT
            'connectivity_to_HG_R',...
            'connectivity_to_pSTG_R',...
            'connectivity_pSTG_PT_R',...
            };
            
        
 for i = 1:size(X,1)
     if numel(X{i})==2
             %x = max([data{:,X{i}(1)},data{:,X{i}(2)}],[],2); % implements and 'OR' test (is any of the structure damaged?)  
             x = sum([data{:,X{i}(1)},data{:,X{i}(2)}],2)/2; % implements and 'AND' test (are all structures damaged?)  
     elseif numel(X{i})==3
             %x = max([data{:,X{i}(1)},data{:,X{i}(2)},data{:,X{i}(3)}],[],2); % implements and 'OR' condition (is any of the structure damaged?) 
             x = sum([data{:,X{i}(1)},data{:,X{i}(2)},data{:,X{i}(3)}],2)/3; % implements and 'AND' condition (are all structure damaged?) 
     end
    data = [ data , table(x,'VariableNames',{varname{i}})];
end
 
 

% Compute logistic regression with clinical status

rowname = {'amusia_mu','amusia_sd','amusia_sem','pwd_mu','pwd_sd','pwd_sem','ctrl_mu','ctrl_sd','ctrl_sem'};
sz = [numel(rowname),size(data,2)];
vartype = repmat({'double'},1,sz(2)) ;
results = table('Size',sz,'VariableTypes',vartype,'VariableNames',data.Properties.VariableNames,'RowNames',rowname);

for i = 2:size(data,2)
    
    results('amusia_mu',i) = {mean(data{amusia,i})};
    results('amusia_sd',i) = {std(data{amusia,i})};
    results('amusia_sem',i)= {results{'amusia_sd',i}/sqrt(size(data{amusia,i},1))};
    
    results('pwd_mu',i) = {mean(data{pwd,i})};
    results('pwd_sd',i) = {std(data{pwd,i})};
    results('pwd_sem',i)= {results{'pwd_sd',i}/sqrt(size(data{pwd,i},1))};
    
    results('ctrl_mu',i) = {mean(data{ctrl,i})};
    results('ctrl_sd',i) = {std(data{ctrl,i})};
    results('ctrl_sem',i)= {results{'ctrl_sd',i}/sqrt(size(data{ctrl,i},1))};
    
    glm = fitglm([data{:,i},lesionSize'],ismember(1:74,pwd));
    results('logistic_pwd_h',i) = {glm.Coefficients.pValue(2)<0.05/(2*size(data,2-1)) * glm.Coefficients.Estimate(2)>0};
    results('logistic_pwd_p',i) = {glm.Coefficients.pValue(2)};
    results('logistic_pwd_p_corr',i) = {glm.Coefficients.pValue(2)*ntests};
    results('logistic_pwd_W',i) = {glm.Coefficients.Estimate(2)};
    results('logistic_pwd_W_se',i) = {glm.Coefficients.SE(2)};
    
    glm = fitglm([data{:,i},lesionSize'],ismember(1:74,amusia));
    results('logistic_amusia_h',i) = {glm.Coefficients.pValue(2)<0.05/(2*size(data,2-1)) * glm.Coefficients.Estimate(2)>0};
    results('logistic_amusia_p',i) = {glm.Coefficients.pValue(2)};
    results('logistic_amusia_p_corr',i) = {glm.Coefficients.pValue(2)*ntests};
    results('logistic_amusia_W',i) = {glm.Coefficients.Estimate(2)};
    results('logistic_amusia_W_se',i) = {glm.Coefficients.SE(2)};

    

end




%% Plot figures

pop_names = {'PWD','Amusia'};
wdth = .35;

for nlist = 1:5
    
    switch nlist
        case 1
            Z = {[9 5 92 13 11 7];[10 6 93 14 12 8]};
            Z_names = {'HG','pSTG','mSTG','aSTG','PT','PP'};
        case 2
            Z = {[4 17];[]};
            Z_names = {'IAP-HG','IAP-pSTG'};
        case 3
            Z = {[2 86 78];[3 87 79]};
            Z_names = {'AR','AF','SLF-III'};
        case 4
            Z = {[68 15 70 84];[69 16 71 85]};
            Z_names = {'EM/IFOF','MdLF','ILF','UF'};
        case 5
            Z = {[96 97 98];[99 100 101]};
            Z_names = {'to HG','to pSTG','to PT'};    
    end
    
    
    
    for npop =1:2
        
        figure('Color','w','Position',[0 0 150+30*numel(Z{1}) 300]);
        set(gca,'Position',[.3 .3 .6 .6]);
        set(gca,'FontSize',16);
        
        hold on;
        
        for j = [-.25 .25 .50 .75 1]
            plot([0 numel(Z{1})+1],[j j],'Color',[.8 .8 .8],'LineWidth',1);
        end
        
        for i=1:numel(Z{1})
            
            if nlist == 2
                barcol1=[0.2 0.2 0.2];
            else
                barcol1=[.4 .4 .4];
            end
            
            
            if npop == 1
                
                bar(i-wdth/2,results{'logistic_pwd_W',Z{1}(i)},'barWidth',wdth,'edgeColor',barcol1,'FaceColor',barcol1);
                errorbar(i-wdth/2,results{'logistic_pwd_W',Z{1}(i)},results{'logistic_pwd_W_se',Z{1}(i)},'Color','k');
                if results{'logistic_pwd_h',Z{1}(i)}
                    text(i-wdth/2,0.1+results{'logistic_pwd_W',Z{1}(i)}+results{'logistic_pwd_W_se',Z{1}(i)},'*','FontSize',30,'HorizontalAlignment','center');
                end
                
                if ~isempty(results{'logistic_pwd_W',Z{2}}) % check if no right area
                    bar(i+wdth/2,results{'logistic_pwd_W',Z{2}(i)},'barWidth',wdth,'edgeColor',[.7 .7 .7],'FaceColor',[.7 .7 .7]);
                    errorbar(i+wdth/2,results{'logistic_pwd_W',Z{2}(i)},results{'logistic_pwd_W_se',Z{2}(i)},'Color','k');
                    if results{'logistic_pwd_h',Z{2}(i)}
                        text(i+wdth/2,0.1+results{'logistic_pwd_W',Z{2}(i)}+results{'logistic_pwd_W_se',Z{2}(i)},'*','FontSize',30,'HorizontalAlignment','center');
                    end
                end
                
            else
                
                bar(i-wdth/2,results{'logistic_amusia_W',Z{1}(i)},'barWidth',wdth,'edgeColor',barcol1,'FaceColor',barcol1);
                errorbar(i-wdth/2,results{'logistic_amusia_W',Z{1}(i)},results{'logistic_amusia_W_se',Z{1}(i)},'Color','k');
                if results{'logistic_amusia_h',Z{1}(i)}
                    text(i-wdth/2,0.1+results{'logistic_amusia_W',Z{1}(i)}+results{'logistic_amusia_W_se',Z{1}(i)},'*','FontSize',30,'HorizontalAlignment','center');
                end
                
                if ~isempty(results{'logistic_amusia_W',Z{2}}) % check if no right area
                    bar(i+wdth/2,results{'logistic_amusia_W',Z{2}(i)},'barWidth',wdth,'edgeColor',[.7 .7 .7],'FaceColor',[.7 .7 .7]);
                    errorbar(i+wdth/2,results{'logistic_amusia_W',Z{2}(i)},results{'logistic_amusia_W_se',Z{2}(i)},'Color','k');
                    if results{'logistic_amusia_h',Z{2}(i)}
                        text(i+wdth/2,0.1+results{'logistic_amusia_W',Z{2}(i)}+results{'logistic_amusia_W_se',Z{2}(i)},'*','FontSize',30,'HorizontalAlignment','center');
                    end
                end
                
            end
            
        end
        
        set(gca,'Xtick',1:numel(Z{1}),'XTickLabel',Z_names);
        ylabel('Weight');
        ytickangle(90);
        xtickangle(90);
        ylim([-.5 1]);
        
        export_fig(['weights_',num2str(nlist),'_',pop_names{npop}],'-m3','-a3','-png','-opengl');
    end
end


