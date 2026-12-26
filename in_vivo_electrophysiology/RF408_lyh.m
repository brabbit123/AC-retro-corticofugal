clear;close all
% index=[];
index = load('G:\A1_Str_IC_SC\index.txt');

%408
% index=[342	101	374	191	384	91	90	249	100	150	248	6	1	406	343	299	122	234	306	301	264	370	138	136	184	280	85	268	147	50	274	215	302	276	159	259	151	308	377	382	214	52	130	293	55	210	335	257	270	51	24
%        367	387	356	395	13	260	76	243	127	285	279	176	14	144	16	224	324	292	330	21	278	98	5	19	116	78	84	8	381	47	398	104	26	142	326	179	169	349	171	102	70	247	120	108	36	405	241	157	187	137	99
%        32	212	288	258	10	289	54	69	318	221	80	313	168	272	124	401	325	119	236	73	396	208	213	177	376	246	263	141	149	229	167	284	320	139	174	2	404	200	397	314	286	194	271	23	182	205	255	354	273	344	319
%        333	353	86	7	245	340	74	267	35	109	190	375	97	321	223	251	357	261	166	379	350	45	83	316	402	113	37	371	193	117	66	294	383	352	217	312	361	170	297	300	164	364	252	146	133	220	165	64	123	53	365
%        183	4	216	298	233	341	30	79	235	380	57	195	160	400	62	81	25	72	48	218	265	18	154	250	322	63	327	60	369	399	189	227	68	43	388	331	386	152	287	106	20	256	92	121	140	118	403	203	11	275	296
%        366	3	173	75	317	105	181	161	219	103	230	385	304	58	239	67	29	44	339	237	307	231	40	407	332	328	206	88	368	135	197	31	358	253	315	378	202	391	155	242	338	262	131	65	9	362	394	283	12	228	392
%        71	111	42	226	114	291	390	33	158	82	93	389	175	110	129	346	211	201	347	41	163	112	209	199	188	134	178	336	198	132	28	185	204	393	329	186	96	254	359	15	303	156	107	128	266	277	115	148	27	290	281
%        240	363	22	153	348	89	337	305	192	17	34	56	95	244	351	126	311	295	225	180	59	238	38	125	61	355	162	232	172	207	87	46	310	39	334	408	360	309	94	372	345	49	77	323	143	222	373	196	269	145	282];
% 

   
%滤波器
fmaxd=20;%截止频率为20Hz、
fs=10000;%采样率10000d
fmaxn=fmaxd/(fs/2);%自然频率
[b,a]=butter(1,fmaxn,'low');
nu = 1;    %%%%rep
threshold=0.02;
starttime = 570;
endtime =1170;

number=0;
spikeall(9,52)=0;
N = 4500;
CompletedData = [];
for i = 1:nu
    data = -inputlvb(N);   
    data(N,408) = 0;
    CompletedData = [CompletedData data];
end
Repetition = size(CompletedData,2)/408;
FCData = [];
for rep=1:Repetition
data=[];
data = CompletedData(:,(1+(rep-1)*408):(408+(rep-1)*408));   
spike=[];
for i=1:8
    for j=1:51
        signal_d = filtfilt(b,a,data(:,index(i,j)));
        data1 = data(:,index(i,j)) - signal_d; 
        FiltedData(:,index(i,j)) = data(:,index(i,j)) - signal_d; 

        SpikeNumber=0;
        ii=1;
    while(ii<(endtime-starttime))  
      if data1(ii+starttime)>=threshold %%%threshold
         ss=-10000; 
         for jj=1:10 
            if data1(ii+jj+starttime)>=ss
               ss=data1(ii+jj+starttime);
            end
         end
        SpikeNumber=SpikeNumber+1;
        ii=ii+10;
      end
       ii=ii+1;   
    end
       spike(9-i,j)=SpikeNumber;  
    end
end

spike(9,:)=0;
spike(:,52)=0;
spikeall=spikeall+spike;
FCData = [FCData FiltedData];

end

spike(9,:)=0;
spike(:,52)=0;

%draw pcolor
scrsz = get(0,'ScreenSize');
figure('Position',[1 scrsz(4)/4 scrsz(3)/4 scrsz(4)/4]) 
gca = pcolor(spikeall);
colorbar;
colormap jet
axis off
set(gca, 'LineStyle','none');

starttime=20;
endtime=N-10;
lengthFM = size(FCData,2);
for i1=1:lengthFM
    data1 = FCData(:,i1);
    SpikeNumber=0;
    i=1;
    while(i<(endtime-starttime))  
      if data1(i+starttime)>=threshold %%%
         ss=-10000; 
         for j=1:10 
            if data1(i+j+starttime)>=ss
               ss=data1(i+j+starttime);
               aa=i+j;
            end
         end
        SpikeNumber=SpikeNumber+1;
        stimulispike(i1,SpikeNumber)=(aa/10+starttime/10);
        i=i+10;
      end
      i=i+1;   
    end 
end


%% calculate R2
startPoints1 = [0 0 30 51];%修改30
gauss = 'A*exp(-0.5*(x-fo)^2/sigma^2)+B';
x = 1:51;
for i = 6:8
    [~,gof] = fit(x',spikeall(i,1:51)',gauss,'Start', startPoints1);
    R2(i-5,:) = gof.rsquare;
end
%% draw psth
scrsz = get(0,'ScreenSize');
figure('Position',[1+scrsz(3)/4 scrsz(4)/4 scrsz(3)/4 scrsz(4)/4]);
histn(:,1) = histc(stimulispike(:),1:1:450);
plot(smooth(histn),'r');hold on;
plot(histn);
axis( [0  N/10 0 max(histn) ]); 

%%

starttime=62;
endtime=119;
hist_treshold = mean(histn(1:50))+3*std(histn(1:50))
hist_mean = mean(histn(1:50))/408*1000/Repetition
ek_fr = mean(histn(starttime:endtime))/408*1000/Repetition
% figure;plot(FiltedData);
Latency = find(histn(51:end)'>hist_treshold,1,'first')
psth=histn/Repetition