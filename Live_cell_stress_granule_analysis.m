
%{
Live_cell_stress_granule_analysis
This is MATLAB code to analyse cytoplasmic stress granules for area fraction and G3BP1 enrichment. We start here with the best-focused images of the stress granules. 
Each field of view opens in turn. We manually draw the cell boundary using a freehand tool. 
The loop stops when you just click an empty area of the image, and then it goes to the next Multi-TIFF image after finishing all the time frames.
The results are compiled in a variable-"all_result1", which can be copied into an Excel.
%}

clc;
clear all;

%% reading the MetaData of your .dv file
dv_folder = 'H:\Stress_granules\LIve_Cell_imaging\2024_12_23_Hela_G3BP1_stables_livecell';
cd(dv_folder);

file = dir('Senescent*.tif');
N=size(file);

%% loop for all files
all_result1=[];result_indispc=[];result_indispc_cyto=[];

for a=4
    
    test = imread(file(a).name);
    [row,col]= size(test);
    Info = imfinfo(file(a).name);
    N = size(Info,1);
    Img = uint16(zeros(row,col,N));
    Img_thr=  uint16(zeros(row,col,N));
    Img_bw=  uint16(zeros(row,col,N));
   
    str2 = file(a).name;
    str1 = regexp(str2,'.tif','split');
    str = str1{1,1};

    Img_2= imread(file(a).name,1);
 
  %% loop for each cell in the image
  flag=1;count=0; all_cyto_mask=[];all_nuc_mask=[];sum_cytomask = uint16(ones(size(Img_2,1),size(Img_2,2)));
  count=0; sum_cytomask = uint16(ones(size(Img_2,1),size(Img_2,2)));
  
  blue = uint16(zeros(size(Img_2,1),size(Img_2,2)));
  Img(:,:,1) = imread(file(a).name,1);
  Img_3 = Img(:,:,1);   
  RGB= cat(3,imadjust(Img_3),blue,blue);

  %%% Remove background
  for b= 1:N 
        Img(:,:,b) = imread(file(a).name,b);
        Img_T1 = imread(file(a).name,b);
        se = strel('disk',7);
        background = imopen(Img_T1,se);
        Img_T2 = Img_T1 - background;
        
        Img_T3 = imgaussfilt(Img_T2,2);
        T1 = adaptthresh(Img_T3,0.005);
        Bw= imbinarize(Img_T3,T1);
        Bw2=Bw.*30000;
        Img_thr(:,:,b)= Img_T3; 
        Img_bw (:,:,b)= Bw;
          
  end

  while (flag)  
       count=count+1;
        
        % create cell mask
        RGB =RGB.*sum_cytomask;
        img=imshow(RGB);title('Select cyto Boundary');
        h = imfreehand;

        cyto_mask0 = createMask(h, img);
        invcyto_mask = uint16(imcomplement(cyto_mask0));
        cyto_mask = uint16(cyto_mask0);
        all_cyto_mask=cat(3,all_cyto_mask,cyto_mask);

        Img_1 = Img(:,:,31); %%%% select the frame for the setting threshold here it is the 31st time point
        sg_bw = Img_thr(:,:,31);
       
        sg_bw_cyto = cyto_mask.*sg_bw;
        lin_sg_bw = double(sg_bw_cyto(sg_bw_cyto >0));
        mn_sg = mean(lin_sg_bw);%%% we will use threshold for all time points, line 147
        sd_sg = std(lin_sg_bw);%%% we will use threshold for all time points, line 147
        mn_thr = 1.2; 
        sd_thr = 0.75;
        sg_thr= sg_bw_cyto > ((mn_thr*mn_sg)+(sd_thr*sd_sg));                   
       
        for i= 1:121% 1:N %%% image stack
        	Img(:,:,i) = imread(file(a).name,i);
       		Img_1 = Img(:,:,i);

        	% compute for flag
        	lin_cell=double(cyto_mask(cyto_mask>0));
        	sum_area=sum(lin_cell);
        	if sum_area > 100
  
            		%%% cytoplasm threshold
            		cyt_1 = Img(:,:,i);
            		cyt_masked = cyto_mask.*cyt_1;
            		ln_cyt = double(cyt_masked(cyt_masked >0));
            		mn_cyt = mean(ln_cyt);
            		sd_cyt = std(ln_cyt);
            		cyt_thr = cyt_masked > ((0.3*mn_cyt)+(0.7*sd_cyt));
            		cyto_mask = imfill(cyt_thr,"holes"); %%%% cytoplasm mask
            		cyto_mask = uint16(cyto_mask);
           
            
            		%%%% SG threshold
           		Img_1 = Img(:,:,i);
           		sg_bw2 = Img_thr(:,:,i);
           		sg_bw2_cyto = cyto_mask.*sg_bw2;
           		sg_thr2= sg_bw2_cyto > ((mn_thr*mn_sg)+(sd_thr*sd_sg));
           		sg_thr2 = uint16(sg_thr2);
           		           

            		% cytoplasm with  no sg
            		sg_thri =uint16(imcomplement(sg_thr2));
           		cyt_nosg_mask = cyto_mask .*  sg_thri; %%%%% final cytoplasm without sg mask
            

             		cytopla2_int =cyto_mask .*Img_1; %%%% real image quati rna
             		lin_I2cytoplasm=double(cytopla2_int(cytopla2_int>0));
             		mn2_cytoplasm = mean (lin_I2cytoplasm);
             		sd2_cytoplasm = std(lin_I2cytoplasm);

             		Condition= string(strcat(str,'_',num2str(count)));
             		Time = i;

            		sg_thr2 = bwareaopen(sg_thr2,5,4);
           		sg_thr2 = uint16(sg_thr2);

          %%%%%%%%%%%%%%% quantification of individual SGs in the cell%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
            		cc2=bwconncomp(sg_thr2,4);
           		Nc=cc2.NumObjects;
            		graindata2= regionprops(cc2,'all');
            		grain_areas2=[graindata2.Area];
            

          		for c=1:Nc

                		area_sg = sum(sum(sg_thr2));
                		grain_cyto = false(size(sg_thr2));
               			grain_cyto(cc2.PixelIdxList{c}) = true;
                		grain_cyto2=uint16(grain_cyto);
                		img_grain_cyto = grain_cyto2.*Img_1;
                		lin_I1grain_cyto=double(img_grain_cyto(img_grain_cyto>0));
                		mn4_grain = mean (lin_I1grain_cyto);
                		sd4_grain = std (lin_I1grain_cyto);
                		sg_enrichment = mn4_grain/mn2_cytoplasm; 
                		grain_cyto = false(size(sg_thr2));
                		grain_cyto(cc2.PixelIdxList{c}) = true; 
                		data_area_cyto =grain_areas2(c);        
                		all_data_cyto=cat(2,data_area_cyto,mn4_grain,sd4_grain,sg_enrichment,mn2_cytoplasm,Condition,i,Time,count,Nc);
                		result_indispc_cyto=cat(1,result_indispc_cyto,all_data_cyto);                           

            	        end
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         
                    
                   cytopla2_int =cyto_mask .*Img_1; %%%% Whole cell
                   lin_I2cytoplasm=double(cytopla2_int(cytopla2_int>0));
                   mn2_cytoplasm = mean (lin_I2cytoplasm);
                   sd2_cytoplasm = std(lin_I2cytoplasm);

                   %%%%add cyto_nofoci_mask
                   cyto_nofoci_int = cyt_nosg_mask .*nm_C2; %%%% cytoplasmic noSG mask
                   lin_I2cyto_nofoci_mask1=double(cyto_nofoci_int(cyto_nofoci_int>0));
                   mn2_cyto_nofoci_mask1 = mean (lin_I2cyto_nofoci_mask1);
                   sd2_cyto_nofoci_mask1 = std(lin_I2cyto_nofoci_mask1);

                   %%%%add cytpla_foci_mask1
                   cytpla_foci_int =sg_thr2 .*Img_1; %%%% only SG
                   lin_I2cytpla_foci_mask1=double(cytpla_foci_int(cytpla_foci_int>0));
                   mn2_sg = mean (lin_I2cytpla_foci_mask1);
                   sd2_sg = std(lin_I2cytpla_foci_mask1);

                   totarea_sg = sum(sum(sg_thr2));
                   totarea_cytoplasm = sum(sum(cyto_mask)); %%%total cell area
                   sgarea_fraction = totarea_sg/totarea_cytoplasm; %%% SG area fraction

                   sg_enrichment = mn2_sg/mn2_cytoplasm; %%SG enr to whole cell


   
           %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
           result1=cat(2, mn2_cytoplasm,sd2_cytoplasm,mn2_cyto_nofoci_mask1,sd2_cyto_nofoci_mask1,mn2_sg, sd_sg,totarea_sg,totarea_cytoplasm,sgarea_fraction,sg_enrichment,Condition,a,count, i,Nc);
           all_result1=cat(1,all_result1,result1);

             
        else
            flag = 0;
        end
       close all; 
   end

  end   
   
   file_nm3 = strcat('Cellmask_untrans_new',str,'.mat');
   save(file_nm3,'all_cyto_mask'); 
end
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
