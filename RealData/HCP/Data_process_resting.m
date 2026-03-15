load 'E:\research\CCA_realdata\ID_LIST.mat'
subjects = cell(209, 3);
for i=1:length(ID_LIST)
    id=ID_LIST(i);
	Data_path=['D:\HCP\',num2str(id),'_3T_rfMRI_REST_fix.zip'];
	unzip(Data_path,num2str(id));
    if ismember(i,[104,134,153,209])
        data=ft_read_cifti(['.\',num2str(id),'\',num2str(id),'\MNINonLinear\Results\rfMRI_REST1_RL\rfMRI_REST1_RL_Atlas_MSMAll_hp2000_clean.dtseries.nii']);
    else
        data=ft_read_cifti(['.\',num2str(id),'\',num2str(id),'\MNINonLinear\Results\rfMRI_REST1_LR\rfMRI_REST1_LR_Atlas_MSMAll_hp2000_clean.dtseries.nii']);
    end
    L_index=[3,5,8,10,12,14,16,18,20 ];
    R_index=L_index+1;
    ROI_series = zeros(9, length(data.time));
    for j=1:9
        B_index=L_index(j);
        ROI=data.brainstructurelabel{1,B_index};
        ROI_label=find(data.brainstructure==B_index);
        Seed=data.pos(ROI_label,:);
        Seed_mean = mean(Seed, 1);
        distances = sqrt(sum((Seed - Seed_mean).^2, 2));
        rows_within_distance = find(distances < 6);
        ROI_series(j,:)=mean(data.dtseries(ROI_label(rows_within_distance),:),1);
    end
    C_mat_L=corr(ROI_series');
    ROI_series = zeros(9, length(data.time));
    for j=1:9
        B_index=R_index(j);
        ROI=data.brainstructurelabel{1,B_index};
        ROI_label=find(data.brainstructure==B_index);
        Seed=data.pos(ROI_label,:);
        Seed_mean = mean(Seed, 1);
        distances = sqrt(sum((Seed - Seed_mean).^2, 2));
        rows_within_distance = find(distances < 6);
        ROI_series(j,:)=mean(data.dtseries(ROI_label(rows_within_distance),:),1);
    end
    C_mat_R=corr(ROI_series');
    subjects{i,1}=id;
    subjects{i,2}=C_mat_L;
    subjects{i,3}=C_mat_R;
    rmdir(num2str(id),'s')
    clearvars -except subjects ID_LIST
end

save('Connect_resting_LR.mat', 'subjects')



