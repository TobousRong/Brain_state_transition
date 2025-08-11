clc
clear all

temp=data_reg{1};

T_timepoint = size(temp,1);
sub_num=size(data_reg,2);

width = 40; % 20 40
step_size=3;

for sub=1:sub_num
    data=data_reg{sub}';  
    for t=1:step_size:T_timepoint-width
        subdata=[];
        subdata=data(:,t:t+width);
        fc=[];
        fc=corr(subdata');                   
        fc(logical(eye(size(fc))))=1;
        fc(fc<0)=0;
        Functional_Connection_Matrix_regression{sub,t}=tril(fc,-1)+triu(fc',0);     
    end
end

for sub=1:sub_num
    data=data_noreg{sub}';  
    for t=1:step_size:T_timepoint-width
        subdata=[];
        subdata=data(:,t:t+width);
        fc=[];
        fc=corr(subdata');                    
        fc(logical(eye(size(fc))))=1;
        fc(fc<0)=0;
        Functional_Connection_Matrix_nonregression{sub,t}=tril(fc,-1)+triu(fc',0);     
    end
end

%%%%%%%%% sFC

clc
clear all
T_timepoint = 152;


FC=cell(sub_num,T_timepoint );
for sub=1:sub_num
  
    data=data_noreg{sub}';
    fc=[];
    fc=corr(data');
    fc(logical(eye(size(fc))))=1;
    %fc(fc<0)=0;
    Functional_Connection_Matrix_nonreg{sub}=tril(fc,-1)+triu(fc',0);

end