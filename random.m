clc;
clear;
close all


N_sub=97;
N_ROI =100;
g = (5:5:100); 
N=100;
Structural_Network = {};

%%
for sub=1:N_sub
    dti_all(sub,:,:)=data_dti{sub};
end
SC =squeeze(mean(dti_all,1));
[Clus_size,Clus_num,SSC] = Structural_HP(SC,N);



%% 
diag_all = SC(triu(true(size(SC)), 1));
diag_all_random = diag_all(randperm(numel(diag_all)));
idx = find(triu(true(size(SC)), 1));
SC(idx) = diag_all_random;
for i =1:size(SC,1)
    SC(:,i)=SC(i,:);
end

SSC(1:100,1:100)=SC;

imagesc(SSC)
caxis([0,1])

%%
for simulations_times=1:100

    Structural_Network = {};
    g = (5:5:80);
    step=0.01;
    timepoints = 50100;
    H_normalized=Structural_network(SSC,100);
    Z=[];
    N_ROI=100;
    for i =1:length(g)
        x=zeros(N_ROI,timepoints);
        signal_nosie = wgn(N_ROI,timepoints,1);
        x=(eye(100)+g(i)*H_normalized)^-1*signal_nosie;
        x(:,1:20000)=[];
        FC=corr(x');
        Functional_Connection_Matrix_modified{i}=FC;
        time_series(i,:,:) = x(:,100:30100);
    end
    tss=time_series;
  nd

%%
for simulations_times=1:1:100
    
    for g=1:1:16
         load(fileName)
        data=A;
        colmeans=mean(data,1);
        data_regression=data-colmeans;
        T_timepoint=151;
        width=30;
        for t=1:T_timepoint-width
            subdata=[];
            subdata=data_regression(:,t:t+width);
            fc=[];
            fc=corr(subdata');
            fc(logical(eye(size(fc))))=1;
            fc(fc<0)=0;
            Functional_Connection_Matrix_regression{g,t}=tril(fc,-1)+triu(fc',0);
        end

    end
end