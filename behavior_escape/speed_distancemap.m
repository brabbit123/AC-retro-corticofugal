close all; clear; clc;


%% =========================
% 参数
%% =========================

average_num = 6;
sample_time = 0.05;


file = "I:\AC retro 文章\review_data\spont\data\txt\IC cno\34.txt";


% 时间范围
t_start = 10;
t_end   = 60;


% 固定速度标尺
V_contral = 200;   % cm/s



%% =========================
% 1. 读取数据
%% =========================

[~,~,ext] = fileparts(file);


time = [];
x = [];
y = [];


switch lower(ext)


    case '.txt'


        fid = fopen(file,'r');


        if fid == -1
            error('TXT无法打开');
        end



        while true


            line = fgetl(fid);


            if ~ischar(line)
                break
            end



            data = sscanf(line,'%f (%f, %f)');


            if numel(data)==3

                time(end+1,1)=data(1);
                x(end+1,1)=data(2);
                y(end+1,1)=data(3);

            end


        end


        fclose(fid);



    case {'.xlsx','.xls'}


        a = readmatrix(file);


        time = a(:,1);
        x = a(:,3);
        y = a(:,4);



    otherwise

        error('不支持文件格式');

end




%% =========================
% 2. 时间筛选
%% =========================

idx = time>=t_start & time<=t_end;


time=time(idx);
x=x(idx);
y=y(idx);



if length(time)<5

    error('时间窗口数据不足');

end



%% =========================
% 3. mm → cm
%% =========================

x=x/10;
y=y/10;




%% =========================
% 4. 距离和速度
%% =========================

dx=diff(x);
dy=diff(y);


s=sqrt(dx.^2+dy.^2);



total_distance=sum(s);


total_time=time(end)-time(1);


mean_speed=total_distance/total_time;



%% =========================
% 5. 滑动速度
%% =========================

M=length(s);


loop_end=M-average_num+1;


v_all=zeros(1,loop_end);


x_t=zeros(1,loop_end);
y_t=zeros(1,loop_end);



for i=1:loop_end


    idx2=i:(i+average_num-1);



    v_all(i)=sum(s(idx2))/...
        ((average_num-1)*sample_time);



    x_t(i)=...
        (x(i)+x(i+average_num-1))/2;


    y_t(i)=...
        (y(i)+y(i+average_num-1))/2;


end




%% =========================
% 6. 输出
%% =========================

disp('======================')

disp(['Distance: ',num2str(total_distance),' cm'])

disp(['Mean speed: ',num2str(mean_speed),' cm/s'])

disp(['Max speed: ',num2str(max(v_all)),' cm/s'])

disp('======================')




%% =========================
% 7. 速度归一化
%% =========================

v_norm=v_all/V_contral;


v_norm(v_norm>1)=1;



cmap=jet(256);




%% =========================
% 8. 创建透明图像
%% =========================


% 图像大小
width = 2400;
height = 1600;



% RGBA透明画布
img=zeros(height,width,4,'uint8');



% 坐标范围

xmin=min(x_t);
xmax=max(x_t);

ymin=min(y_t);
ymax=max(y_t);



% 坐标映射到像素

xp=round((x_t-xmin)/(xmax-xmin)*(width-1))+1;


yp=round((y_t-ymin)/(ymax-ymin)*(height-1))+1;


% 翻转Y方向
yp=height-yp+1;




%% =========================
% 9. 绘制轨迹
%% =========================


% ⭐线宽
line_width = 20;



for i=1:length(xp)-1


    % 根据速度取颜色

    cidx=round(v_norm(i)*255)+1;


    color=cmap(cidx,:);


    rgb=uint8(color*255);



    % 两点插值

    xx=linspace(xp(i),xp(i+1),30);

    yy=linspace(yp(i),yp(i+1),30);




    for j=1:length(xx)


        xi=round(xx(j));
        yi=round(yy(j));



        % 增加线宽

        for dx=-line_width:line_width

            for dy=-line_width:line_width


                xii=xi+dx;
                yii=yi+dy;



                if xii>=1 && xii<=width && ...
                   yii>=1 && yii<=height



                    img(yii,xii,1)=rgb(1);
                    img(yii,xii,2)=rgb(2);
                    img(yii,xii,3)=rgb(3);


                    % alpha透明度

                    img(yii,xii,4)=255;



                end


            end

        end


    end


end




%% =========================
% 10. 保存透明PNG
%% =========================


RGB=img(:,:,1:3);

Alpha=img(:,:,4);



output_name='trajectory_transparent.png';



imwrite(RGB,...
    output_name,...
    'png',...
    'Alpha',Alpha);



disp('======================')
disp('透明轨迹图生成完成')
disp(output_name)
disp('======================')