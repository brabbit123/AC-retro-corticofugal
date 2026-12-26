function out=inputlvb(numberofscan)
%input recording data
%numberofscan=3500;
[xfn,xpn]=uigetfile('*.lvb');
fn=fullfile(xpn,xfn);
fid=fopen(fn,'r','b');
out=fread(fid,[numberofscan, inf],'single','b' );
fclose(fid);