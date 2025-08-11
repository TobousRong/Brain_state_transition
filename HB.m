
clc
clear all

Functional_Connection_Matrix=Functional_Connection_Matrix_nonregression;

channel_num = size(Functional_Connection_Matrix{1,1},1);
tps_num = size(Functional_Connection_Matrix,2);
sub_num = size(Functional_Connection_Matrix,1);
    
for sub =1:sub_num 
    sub
    for nTimepoint = 1:1:tps_num
        FC = Functional_Connection_Matrix{sub,nTimepoint};
        
        [FEC FE]=eig(FC);
        [Clus_num,Clus_size] = Functional_HP2(FC,channel_num);
        
        [Hin,Hse,HF] =Balance(FC,channel_num,Clus_size,Clus_num);
        
        x_balance(sub,nTimepoint) = Hin-Hse;
        x_Hin(sub,nTimepoint) = Hin;
        x_Hse(sub,nTimepoint) = Hse;
        
        H1=(diag(HF)*flipud((FEC.^2)'));
        
        IN{sub,nTimepoint} = H1(1,:);
        IM{sub,nTimepoint} = sum(H1(2:channel_num,:));
        nodal_Balance{sub,nTimepoint} = H1(1,:)-sum(H1(2:channel_num,:));
    end
end


% HB=mean(nodal_Balance,2);