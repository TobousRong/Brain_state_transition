
clc
clear all

for winows_step_i= 1:3

    windows_step = {'windows40_sliding3','windows30_sliding3','windows20_sliding3','windows40_sliding2','windows30_sliding2','windows20_sliding2','windows40_sliding1','windows30_sliding1','windows20_sliding1'};
  
    % Functional_Connection_Matrix= Functional_Connection_Matrix_regression;

   
    cc= Functional_Connection_Matrix_regression;
    for sub=1:size(cc,1)
        j=1;
        for i =1:3:size(cc,2)
            Functional_Connection_Matrix{sub,j} = cc{sub,i};
            j=j+1;
        end
    end

    tps_num = size(Functional_Connection_Matrix,2);
    sub_num = size(Functional_Connection_Matrix,1);
    channel_num = size(Functional_Connection_Matrix{1,1},1);

    N_ROI = channel_num;
    time_windows_Number = tps_num ;

    gamma = 1;
    omega = 1;
    S={};
    SR={};

    for times_iteration=1:1:100

        Q_eachtime = [];
        B_eachtime = {};
        S_eachtime = {};

        for sub = 1:sub_num
            sub
            Functional_Connection_Matrix_sub = {};
            Functional_Connection_Matrix_sub = Functional_Connection_Matrix(sub,:);
            B_eachtime{sub} = spalloc(N_ROI*time_windows_Number,N_ROI*time_windows_Number,N_ROI*N_ROI*time_windows_Number+2*N_ROI*time_windows_Number);
            twomiu = 0;
            for s = 1:time_windows_Number
                k = sum(Functional_Connection_Matrix_sub{s});
                twom = sum(k);
                twomiu = twomiu + twom;
                indx = [1:N_ROI] + (s-1)*N_ROI;
                B_eachtime{sub}(indx,indx) = Functional_Connection_Matrix_sub{s} - gamma * k' * k / twom;   %Functional_Connection_Matrix_sub维度有问题
            end
            twomiu = twomiu + 2 * omega * N_ROI * (time_windows_Number-1);
            B_eachtime{sub} = B_eachtime{sub} + omega * spdiags(ones(N_ROI*time_windows_Number,2),[-N_ROI,N_ROI],N_ROI*time_windows_Number,N_ROI*time_windows_Number);
            [ss,q] = genlouvain(B_eachtime{sub});
            Q_eachtime(sub,1) = q / twomiu;
            S_eachtime{sub} = reshape(ss,N_ROI,time_windows_Number);
        end


        QH = [];
        switching_rate = [];
        for sub = 1:sub_num
            for i = 1:N_ROI
                QH(sub,i) = 0;
                for j = 1:time_windows_Number-1
                    if S_eachtime{1,sub}(i,j+1)-S_eachtime{1,sub}(i,j) ~= 0
                        QH(sub,i) = QH(sub,i)+1;
                    end
                end
            end
        end
        switching_rate = QH/(time_windows_Number-1)*100;  %切换率

        S{times_iteration} = S_eachtime;
        SR{times_iteration} = switching_rate ;
    end

 

end
