function [out,xfn,xpn]=inputlvb(numberofscan)
%input recording data
%numberofscan=3500;
[xfn,xpn]=uigetfile('*.lvb');%使用该函数可以用鼠标选择文件，限制为.lvb文件
                             %xfn返回选中文件的名字，xpn返回选中文件的路径
fn=fullfile(xpn,xfn); %合并路径与文件名，xpn/xfn
fid=fopen(fn,'r','b'); %以只读方式打开fn，且为二进制
out=fread(fid,[numberofscan, inf],'single','b' );  %读取二进制文件当中的数据
fclose(fid);  %关闭已经打开的文件
end
