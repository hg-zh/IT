load 'E:\research\CCA_realdata\ID_LIST.mat'
subjects = cell(209, 2,5);
mov_of_Int = {'lf','rf','lh','rh','t'};
for i=1:length(ID_LIST)
    id=ID_LIST(i);
	Data_path=['D:\HCP_motor\',num2str(id),'_3T_tfMRI_MOTOR_preproc.zip'];
	unzip(Data_path,'temp');
	data=ft_read_cifti(['.\temp\',num2str(id),'\MNINonLinear\Results\tfMRI_MOTOR_LR\tfMRI_MOTOR_LR_Atlas_MSMAll.dtseries.nii']);
    L_index=[3,5,8,10,12,14,16,18,20 ];
    R_index=L_index+1;
    for k=1:length(mov_of_Int)
        T_list=readtable(['.\temp\',num2str(id),'\MNINonLinear\Results\tfMRI_MOTOR_LR\EVs\',mov_of_Int{1,k}  ,'.txt']);
        time_id_1=find(data.time>=T_list{1,1} & data.time <= T_list{1,1}+T_list{1,2});
        time_id_2=find(data.time>=T_list{2,1} & data.time <= T_list{2,1}+T_list{2,2});
        time_id=[time_id_1,time_id_2];
        ROI_series = zeros(9, length(time_id));
        for j=1:9
            B_index=L_index(j);
            ROI=data.brainstructurelabel{1,B_index};
            ROI_label=find(data.brainstructure==B_index);
            Seed=data.pos(ROI_label,:);
            Seed_mean = mean(Seed, 1);
            distances = sqrt(sum((Seed - Seed_mean).^2, 2));
            rows_within_distance = find(distances < 6);
            ROI_series(j,:)=mean(data.dtseries(ROI_label(rows_within_distance), time_id),1);
        end
        C_mat_L=corr(ROI_series');
        ROI_series = zeros(9, length(time_id));
        for j=1:9
            B_index=R_index(j);
            ROI=data.brainstructurelabel{1,B_index};
            ROI_label=find(data.brainstructure==B_index);
            Seed=data.pos(ROI_label,:);
            Seed_mean = mean(Seed, 1);
            distances = sqrt(sum((Seed - Seed_mean).^2, 2));
            rows_within_distance = find(distances < 6);
            ROI_series(j,:)=mean(data.dtseries(ROI_label(rows_within_distance),time_id),1);
        end
        C_mat_R=corr(ROI_series');
        subjects{i,1,k}=C_mat_L;
        subjects{i,2,k}=C_mat_R;
    end
    rmdir('temp','s')
    clearvars -except subjects ID_LIST mov_of_Int
end

save('Connect_motor_LR_subM.mat', 'subjects')


