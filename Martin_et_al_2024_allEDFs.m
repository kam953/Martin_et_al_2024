% Analysis for Martin, et al (2023)

% Figure 1: describes stable performance in auditory task 
% Figure 2: describes the long-term influence of VNS (or sham) pairing on task performance 
% Figure 3: describes the acute influence of VNS (or sham) pairing on task
% performance
% Figure 4: 
% Figure 5:
% Figure 6: 
% Figure 7: 
%
%% clear all variables, close all figs
clearvars
close all 
clc
%% edf 1a
clearvars
load('LICKING_EXTRACTED.mat'); 
figure; 
x=[-17:.05:229.8];
for j=1:6
    plot(x,smooth(LICKING(j).hist,5)); hold on;
end
xlim([-1.5 4]);
%% edf 1b
clearvars
load('LICKING_EXTRACTED.mat'); 
x=[-17:.05:229.8];
ind=find(x>0 & x<=1);
ind2=find(x>2 & x<=3);
for j=1:6
    lickmean(j,:)=[mean(LICKING(j).hist(ind)) mean(LICKING(j).hist(ind2))];
end
figure; 
plot(lickmean','color',[0.8 0.8 0.8]); hold on; 
errorbar([0.75 2.25], mean(lickmean), std(lickmean),'k.');
box off; 
set(gcf,'color','w');
% stats
[~,p]=ttest(lickmean(:,1), lickmean(:,2));
%% edf 1c 
clearvars
load('BEHAVIOR_learning.mat');
numanimals=size(BEHAVIOR,2);
for i=1:numanimals
    clear s2ind pc nt s ind numto80
    pc=[BEHAVIOR(i).d(:).pcorr];
    nt=[BEHAVIOR(i).d(:).numt];
    s=find(pc>=0.75&nt==2);
    si=find(s>3,1,'first');
    s=s(si);
    [~,~,ind]=unique(BEHAVIOR(i).a(:,1));
    BEHAVIOR(i).s1(:,1)=find(ind==s,1,'first'); 
    BEHAVIOR(i).s1(:,2)=s;
    s2ind=find(nt>2,1,'first');
    numsess=numel(BEHAVIOR(i).d);
    x=[(-s2ind+1):1:(numsess-s2ind)];
    mins(i,:)=min(x);
    maxs(i,:)=max(x);
    for j=1:numsess
        BEHAVIOR(i).d(j).x=x(j);
    end
end

PCORR=nan(numanimals,max(maxs));
x=min(mins):1:(max(maxs));
for i=1:numanimals
    ib=find(x==BEHAVIOR(i).d(1).x);
    ie=ib+numel(BEHAVIOR(i).d)-1;
    PCORR(i,ib:ie)=[BEHAVIOR(i).d(:).pcorr];
    BEHAVIOR(i).s=BEHAVIOR(i).d(1).x;
end
PCORR(PCORR==0)=NaN;
tonorm=nanmean(PCORR(:,41:43),2);
PCORR_s3=PCORR(:,41:end)-tonorm;
% sPCORR_s3=nanmean(38,37);
for j=1:37
    sPCORR_s3(:,j)=mean(PCORR_s3(:,j:j+1),2);
end
mi=max(sPCORR_s3');
[~,i]=sort(mi,'descend');
figure; imagesc(sPCORR_s3(i,:))
caxis([-.25 .25])
colormap(redblue);
box off;
set(gcf,'color','w')
set(gca,'fontsize',12)


%% edf 1d
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
for j=1:numani
    clear i mai nums3 pcorr spcorr
    i=find([BEHAVIOR(j).d(:).numt]==9);
    pcorr=[BEHAVIOR(li(j)).d(i).pcorr];
    pcorr=[pcorr, [vnsANALYSIS(si(j)).noVNSdata(:).pcorrall]];
    spcorr=smooth(pcorr,3)'; 
    [~,mai]=max(spcorr);
    nums3=size(pcorr,2);
    pcorr_means(j,:)=spcorr(mai);
    pcDaysCorr(j,1)=nums3;
    maxDays(j,1)=mai;
end
[R,p]=corrcoef(pcDaysCorr(:,1),pcorr_means(:,1));
figure; 
plot(pcDaysCorr(:,1),pcorr_means(:,1),'k.'); hold on;
box off; 
set(gcf,'color','w');

%% edf 1e

clearvars;
close all;
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,~]=find(compind==1);

all=nan(38,41); 
combo=[];
for i=1:38
    clear pc  s3i
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    for k=1:size(vnsANALYSIS(si(i)).noVNSdata,2)
        pc=[pc; vnsANALYSIS(si(i)).noVNSdata(k).pcorrall];
    end
    all(i,1:size(pc,1))=pc;
end

groups=1:1:40;
smoothed=nan(38,40); 
all_slope=nan(38,40); 
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
    numind=find(isnan(all(k,:))==0,1,'last');
    for j=2:39
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

days=nan(38,1);
for j=1:38
    days(j,:)=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01,1,'first')+4;
end

figure; violin(days); 
hold on; 
plotSpread(days);
box off; 
set(gcf,'color','w'); 
grid on;


%% edf 1f

clearvars;
close all;
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,~]=find(compind==1);

all=nan(38,41); 
combo=[];
for i=1:38
    clear pc  s3i
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    for k=1:size(vnsANALYSIS(si(i)).noVNSdata,2)
        pc=[pc; vnsANALYSIS(si(i)).noVNSdata(k).pcorrall];
    end
    all(i,1:size(pc,1))=pc;
end

groups=1:1:40;
smoothed=nan(38,40); 
all_slope=nan(38,40); 
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
    numind=find(isnan(all(k,:))==0,1,'last');
    for j=2:39
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

for j=1:38
    val=[]; val1=[]; clear x;
    days(j,:)=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01,1,'first')+4;
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    perf_all(j,:)=[smoothed(j,val_all(1)), smoothed(j,val_all(2))];
    [hv(j,:),pv(j,:)]=ttest(vals(j).all(:,val_all(1)), vals(j).all(:,val_all(2)));
end

figure; 
colors =[0.8 0.8 0.8; 0.4 0.4 0.4];
for j=1:38
    plot([1 2], perf_all(j,:), 'color',colors(hv(j)+1,:)); 
    hold on; 
end
xlim([0.5 2.5]); box off; 
set(gcf,'color','w'); 
ylim([0 1]);

[h,p]=ttest(perf_all(:,1), perf_all(:,2)); 

%% edf 1g

clearvars;
close all;
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,~]=find(compind==1);

all=nan(38,41); 
combo=[];
for i=1:38
    clear pc  s3i
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    for k=1:size(vnsANALYSIS(si(i)).noVNSdata,2)
        pc=[pc; vnsANALYSIS(si(i)).noVNSdata(k).pcorrall];
    end
    all(i,1:size(pc,1))=pc;
end

groups=1:1:40;
smoothed=nan(38,40); 
all_slope=nan(38,40); 
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
    numind=find(isnan(all(k,:))==0,1,'last');
    for j=2:39
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

for j=1:38
    val=[]; val1=[]; clear x;
    days(j,:)=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01,1,'first')+4;
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    perf_all(j,:)=[smoothed(j,val_all(1)), smoothed(j,val_all(2))];
    h(j,:)=ttest(vals(j).all(:,val_all(1)), vals(j).all(:,val_all(2)));
    perf_all_extended(j,:)=[smoothed(j,val_all(1)), smoothed(j,val_all(2)) smoothed(j,val_all(end))];
    vals(j).tocomp=[vals(j).all(:,val_all(1)) vals(j).all(:,val_all(2)) vals(j).all(:,val_all(end))];
end

ind=find(h==1); 
for j=1:numel(ind)
    [~,~,stats(j).allvals]=anova1(vals(ind(j)).tocomp ,1:1:3,'off');
    stats(j).ca=multcompare(stats(j).allvals,'display','off');
end

figure; 
plot(perf_all_extended(ind,:)', 'color', [0.8 0.8 0.8]); 
box off; 
set(gcf,'color','w'); 
%% edf 1h

clearvars;
close all;
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,~]=find(compind==1);

all=nan(38,41); 
combo=[];
for i=1:38
    clear pc  s3i
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    for k=1:size(vnsANALYSIS(si(i)).noVNSdata,2)
        pc=[pc; vnsANALYSIS(si(i)).noVNSdata(k).pcorrall];
    end
    all(i,1:size(pc,1))=pc;
end

smoothed=nan(38,40); 
all_slope=nan(38,40); 
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
    numind=find(isnan(all(k,:))==0,1,'last');
    for j=2:39
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

for j=1:38
    days(j,:)=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01,1,'first')+4;
    day1_stable_perf(j,:)=smoothed(j,days(j));
end

figure; 
violin(day1_stable_perf); 
hold on; 
plotSpread(day1_stable_perf); 
box off; 
grid on; 
set(gcf,'color','w'); 
legend off; 
ylim([0 1]); 

%% edf 1i
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,~]=find(compind==1);

quartoct=nan(38,41); 
halfoct=nan(38,41);
quartoct_un=nan(38,41); 
halfoct_un=nan(38,41);
oneoct=nan(38,41);
cent=nan(38,41); 
easiest=nan(38,41); 
all=nan(38,41); 
combo=[];
for i=1:38
    clear pleft cn pc pcf pleftnorm s3i
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        pcf(k,:)=BEHAVIOR(i).d(s3i(k)).tcorr;
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    for k=1:size(vnsANALYSIS(si(i)).noVNSdata,2)
        pcf=[pcf; vnsANALYSIS(si(i)).noVNSdata(k).D.tcorr'];
        pc=[pc; vnsANALYSIS(si(i)).noVNSdata(k).pcorrall];
    end
    pleft=[1-pcf(:,1:4), pcf(:,5), 1-pcf(:,6:end)];  
    all(i,1:size(pc,1))=pc;
    pl(i).pleft=pleft;
end

groups=1:1:40;
smoothed=nan(38,40); 
all_slope=nan(38,40); 
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
    numind=find(isnan(all(k,:))==0,1,'last');
    pl(k).pleft(numind+1,1:9)=nan; 
    for j=2:numind
        pl(k).spleft(j-1,:)=nanmean(pl(k).pleft(j-1:j+1,:));
    end
    for j=2:39
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

days=nan(38,1);
for j=1:38
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    spl_dayones3(j,:)=pl(j).spleft(1,:); 
    spl_stable1(j,:)=pl(j).spleft(val_all(1),:);
    spl_stable2(j,:)=pl(j).spleft(val_all(2),:);
end

x=[-1.5 -1 -.5 -.25 0 .25 .5 1 1.5];
figure;
subplot(131);
plot(x,spl_dayones3','color',[0.8 0.8 0.8]); hold on;
errorbar(x,nanmean(spl_dayones3),std(spl_dayones3)./sqrt(38),'k','marker', '.','markersize',20,'capsize',0);
box off;
subplot(132);
plot(x,spl_stable1','color',[0.8 0.8 0.8]); hold on;
errorbar(x,nanmean(spl_stable1),std(spl_stable1)./sqrt(38),'k','marker','.','markersize',20,'capsize',0);
box off;
subplot(133);
plot(x,spl_stable2','color',[0.8 0.8 0.8]); hold on;
errorbar(x,nanmean(spl_stable2),std(spl_stable2)./sqrt(38),'k','marker','.','markersize',20,'capsize',0);
box off;
set(gcf,'color','w');

%% EDF 2a
clearvars;
close all;
load('REWARD_MOD_BEHAVIOR.mat'); 
figure;
for i=1:6
    vals(i).pleft=nan(48,9);
    clear pleft  pcf pleftnorm s3i smallrew numtri
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        numtri(k,:)=size(BEHAVIOR(i).d(s3i(k)).data,1);
    end
    smallrew=numtri>200;  
    s3i=s3i(smallrew);                                                     % only include sessions with small rewards
    for k=1:size(s3i,2)
        pcf(k,:)=BEHAVIOR(i).d(s3i(k)).tcorr;
    end
    pleft=[1-pcf(:,1:4), pcf(:,5), 1-pcf(:,6:end)];  
    vals(i).pleft(1:size(pleft,1),:)=pleft;
    subplot(1,6,i); 
    imagesc(vals(i).pleft); 
    colormap(redblue);
    caxis([0 1]); 
end

%% EDF2b

clearvars;
close all;
load('REWARD_MOD_BEHAVIOR.mat'); 
all=nan(6,48); 

for i=1:6
    clear pleft cn pc pcf pleftnorm s3i smallrew numtri
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        numtri(k,:)=size(BEHAVIOR(i).d(s3i(k)).data,1);
    end
    smallrew=numtri>200;  
    s3i=s3i(smallrew);                                                     % only include sessions with small rewards
    for k=1:size(s3i,2)
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    all(i,1:size(pc,1))=pc;
end

smoothed=nan(6,47); 
all_slope=nan(6,46); 
for k=1:6
    for j=2:47
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
    for j=2:46
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

for j=1:6
    days(j,:)=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01,1,'first')+4;
end

figure; 
violin(days); 
hold on; 
plotSpread(days); 
box off; 
grid on; 
set(gcf,'color','w'); 

%% EDF 2c
clearvars;
close all;
load('REWARD_MOD_BEHAVIOR.mat'); 
all=nan(6,48); 

for i=1:6
    clear pc s3i smallrew numtri
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        numtri(k,:)=size(BEHAVIOR(i).d(s3i(k)).data,1);
    end
    smallrew=numtri>200;  
    s3i=s3i(smallrew);                                                     % only include sessions with small rewards
    for k=1:size(s3i,2)
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    all(i,1:size(pc,1))=pc;
end

smoothed=nan(6,47); 
all_slope=nan(6,46); 
for k=1:6
    for j=2:47
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
    for j=2:46
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

groups=1:1:6;
for j=1:6
    totdays(j,:)=find(isnan(all_slope(j,:))==1,1,'first');
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    ave_perf(j,:)=[smoothed(j,val_all(1)), smoothed(j,totdays(j))];
    h(j,:)=ttest(vals(j).all(:,val_all(1)), vals(j).all(:,totdays(j)));
end

figure; 
colors =[0.8 0.8 0.8; 0.4 0.4 0.4];
for j=1:6
    plot([1 2], ave_perf(j,:), 'color',colors(h(j)+1,:)); 
    hold on; 
end
errorbar([0.75 2.25], mean([ave_perf]), std(ave_perf)./sqrt(6),'k.','markersize',20, 'capsize',0); 
box off; 
set(gcf,'color','w');
xlim([0.5 2.5]);
ylim([0 1]); 
ylabel('Performance (%)'); 
%% EDF 2d
    clearvars;
close all;
load('REWARD_MOD_BEHAVIOR.mat'); 
quartoct=nan(6,48); 
halfoct=nan(6,48);
oneoct=nan(6,48);
all=nan(6,48); 

for i=1:6
    clear pleft cn pc pcf pleftnorm s3i smallrew numtri
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        numtri(k,:)=size(BEHAVIOR(i).d(s3i(k)).data,1);
    end
    smallrew=numtri>200;  
    s3i=s3i(smallrew);                                                     % only include sessions with small rewards
    for k=1:size(s3i,2)
        pcf(k,:)=BEHAVIOR(i).d(s3i(k)).tcorr;
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    pleft=[1-pcf(:,1:4), pcf(:,5), 1-pcf(:,6:end)];  
    cn=pleft(1,5);
    all(i,1:size(pc,1))=pc;
    for k=1:size(pleft,1)
        clear diff
        quartoct(i,k)=nanmean(pleft(k,[4 6]));
        halfoct(i,k)=nanmean(pleft(k,[3 7]));
        oneoct(i,k)=nanmean(pleft(k,[2 8]));
    end
end

smoothed=nan(6,47); 
smoothedhalf=nan(6,47); 
smoothedquart=nan(6,47); 
smoothedoct=nan(6,47);
all_slope=nan(6,46); 
for k=1:6
    for j=2:47
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
        smoothedhalf(k,j-1)=nanmean(halfoct(k,j-1:j+1));
        smoothedquart(k,j-1)=nanmean(quartoct(k,j-1:j+1));
        smoothedoct(k,j-1)=nanmean(oneoct(k,j-1:j+1));
    end
    for j=2:46
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        vals(k).quart(:,j-1)=smoothedquart(k,j-1:j+1); 
        vals(k).half(:,j-1)=smoothedhalf(k,j-1:j+1); 
        vals(k).oct(:,j-1)=smoothedoct(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

groups=1:1:6;
for j=1:6
    totdays(j,:)=find(isnan(all_slope(j,:))==1,1,'first');
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    ave_perf_q(j,:)=[smoothedquart(j,val_all(1)),smoothedquart(j,totdays(j))];
    ave_perf_h(j,:)=[smoothedhalf(j,val_all(1)),smoothedhalf(j,totdays(j))];
    ave_perf_o(j,:)=[smoothedoct(j,val_all(1)),smoothedoct(j,totdays(j))];
    [hq(j,:),pq(j,:)]=ttest(vals(j).quart(:,val_all(1)), vals(j).quart(:,totdays(j)));
    [hh(j,:),ph(j,:)]=ttest(vals(j).half(:,val_all(1)), vals(j).half(:,totdays(j)));
    [ho(j,:),po(j,:)]=ttest(vals(j).oct(:,val_all(1)), vals(j).oct(:,totdays(j)));
end

figure; 
colors =[0.8 0.8 0.8; 0.4 0.4 0.4];
for j=1:6
    subplot(131);
    plot([1 2], ave_perf_q(j,:), 'color',colors(hq(j)+1,:)); 
    hold on; 
    subplot(132);
    plot([1 2], ave_perf_h(j,:), 'color',colors(hh(j)+1,:)); 
    hold on; 
    subplot(133);
    plot([1 2], ave_perf_o(j,:), 'color',colors(ho(j)+1,:)); 
    hold on; 
end
subplot(131); 
errorbar([0.75 2.25], mean([ave_perf_q]), std(ave_perf_q)./sqrt(6),'k.','markersize',20, 'capsize',0);
box off; 
xlim([0.5 2.5]); 
ylim([0 1]); 
ylabel('Reported center (%)'); 
subplot(132); 
errorbar([0.75 2.25], mean([ave_perf_h]), std(ave_perf_h)./sqrt(6),'k.','markersize',20, 'capsize',0); 
box off; 
xlim([0.5 2.5]); 
ylim([0 1]); 
subplot(133); 
errorbar([0.75 2.25], mean([ave_perf_o]), std(ave_perf_o)./sqrt(6),'k.','markersize',20, 'capsize',0); 
box off; 
xlim([0.5 2.5]); 
ylim([0 1]); 
set(gcf,'color','w'); 

% stats 
[h_q_all,p_q_all]=ttest(ave_perf_q(:,1),ave_perf_q(:,2)); 
[h_h_all,p_h_all]=ttest(ave_perf_h(:,1),ave_perf_h(:,2)); 
[h_o_all,p_o_all]=ttest(ave_perf_o(:,1),ave_perf_o(:,2)); 

%% edf 2f
clearvars
load('REWARD_MOD_BEHAVIOR.mat'); 
for j=1:6
    clear s3 numtri bigrew bri
    s3=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(s3)
        numtri(k,:)=size(BEHAVIOR(j).d(s3(k)).data,1);
        bigrew(k,:)=numtri(k,:)<200;

    end
    bri=find(bigrew==1,1,'first');
    rewmod(j).pre=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).tcorr];
    rewmod(j).prerc=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).rawcorr];
    rewmod(j).pret=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).tchoice];
    rewmod(j).pretot=numtri((bri-5):(bri-1));
    rewmod(j).dur=[BEHAVIOR(j).d(s3(bri):end).tcorr];
    rewmod(j).durrc=[BEHAVIOR(j).d(s3(bri):end).rawcorr];
    rewmod(j).durt=[BEHAVIOR(j).d(s3(bri):end).tchoice];
    rewmod(j).durtot=numtri(bri:end);
end

for j=1:6
    clear s3 numtri bigrew bri
    s3=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(s3)
        numtri(k,:)=size(BEHAVIOR(j).d(s3(k)).data,1);
        bigrew(k,:)=numtri(k,:)<200;
    end
    bri=find(bigrew==1,1,'first');
    beh(j).pcorr=[BEHAVIOR(j).d(s3:s3(bri-1)).tcorr];
    beh(j).prepcent=[1-beh(j).pcorr(1:4,:);beh(j).pcorr(5,:);1-beh(j).pcorr(6:end,:)];
end

pcorr=nan(6,18);
for j=1:6
    num=5+size(rewmod(j).dur,2);
    pcorr(j,1:num)=[sum(rewmod(j).prerc)./sum(rewmod(j).pret) sum(rewmod(j).durrc)./sum(rewmod(j).durt)];
end
figure; imagesc(pcorr)
caxis([0.4 1]); colormap(redblue)
hold on; plot([5.5 5.5], [0.5 6.5],'k--');

%% edf 2g
clearvars
load('REWARD_MOD_BEHAVIOR.mat'); 
for j=1:6
    clear s3 numtri bigrew bri
    s3=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(s3)
        numtri(k,:)=size(BEHAVIOR(j).d(s3(k)).data,1);
        bigrew(k,:)=numtri(k,:)<200;

    end
    bri=find(bigrew==1,1,'first');
    rewmod(j).pre=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).tcorr];
    rewmod(j).prerc=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).rawcorr];
    rewmod(j).pret=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).tchoice];
    rewmod(j).pretot=numtri((bri-5):(bri-1));
    rewmod(j).dur=[BEHAVIOR(j).d(s3(bri):end).tcorr];
    rewmod(j).durrc=[BEHAVIOR(j).d(s3(bri):end).rawcorr];
    rewmod(j).durt=[BEHAVIOR(j).d(s3(bri):end).tchoice];
    rewmod(j).durtot=numtri(bri:end);
end

for j=1:6
    ppc(j,:)=mean(rewmod(j).pre,2); 
    dpc(j,:)=mean(rewmod(j).dur(:,end-4:end),2); 
end
ppl=[1-ppc(:,1:4) ppc(:,5) 1-ppc(:,6:end)]; 
dpl=[1-dpc(:,1:4) dpc(:,5) 1-dpc(:,6:end)]; 

figure; 
subplot(121); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], ppl,'color',[0.8 0.8 0.8]); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ppl), 'k', 'linewidth',2);
box off;
subplot(122); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], dpl,'color',[0.8 0.8 0.8]); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(dpl), 'k', 'linewidth',2); 
box off; 
set(gcf,'color','w'); 

%% edf 2h
clearvars
load('REWARD_MOD_BEHAVIOR.mat'); 
for j=1:6
    clear s3 numtri bigrew bri
    s3=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(s3)
        numtri(k,:)=size(BEHAVIOR(j).d(s3(k)).data,1);
        bigrew(k,:)=numtri(k,:)<200;

    end
    bri=find(bigrew==1,1,'first');
    rewmod(j).pre=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).tcorr];
    rewmod(j).prerc=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).rawcorr];
    rewmod(j).pret=[BEHAVIOR(j).d((s3(bri)-5):(s3(bri)-1)).tchoice];
    rewmod(j).pretot=numtri((bri-5):(bri-1));
    rewmod(j).dur=[BEHAVIOR(j).d(s3(bri):end).tcorr];
    rewmod(j).durrc=[BEHAVIOR(j).d(s3(bri):end).rawcorr];
    rewmod(j).durt=[BEHAVIOR(j).d(s3(bri):end).tchoice];
    rewmod(j).durtot=numtri(bri:end);
end

for j=1:6
    pcp(j,:)=[sum(sum(rewmod(j).prerc([3, 7],:)))./sum(sum(rewmod(j).pret([3, 7],:))) sum(sum(rewmod(j).prerc([4 6],:)))./sum(sum(rewmod(j).pret([4 6],:))) sum(rewmod(j).prerc(5,:))./sum(rewmod(j).pret(5,:))];
    pcd(j,:)=[sum(sum(rewmod(j).durrc([3, 7],:)))./sum(sum(rewmod(j).durt([3, 7],:))) sum(sum(rewmod(j).durrc([4 6],:)))./sum(sum(rewmod(j).durt([4 6],:))) sum(rewmod(j).durrc(5,:))./sum(rewmod(j).durt(5,:))];
end

figure;
plot([1 2], [pcp(:,1) pcd(:,1)],'k');
hold on;
plot([2.5 3.5], [pcp(:,2) pcd(:,2)],'k');
plot([4 5], [pcp(:,3) pcd(:,3)],'k');
errorbar([0.9 2.1], mean([pcp(:,1) pcd(:,1)]),std([pcp(:,1) pcd(:,1)]),'k.', 'markersize', 10, 'capsize',0);
hold on;
errorbar([2.4 3.6], mean([pcp(:,2) pcd(:,2)]),std([pcp(:,2) pcd(:,2)]),'k.', 'markersize', 10, 'capsize',0);
errorbar([3.9 5.1], mean([pcp(:,3) pcd(:,3)]),std([pcp(:,3) pcd(:,3)]),'k.', 'markersize', 10, 'capsize',0);
xlim([0.5 5.5]);

[h(1),p(1)]=ttest(pcp(:,1), pcd(:,1));
[h(2),p(2)]=ttest(pcp(:,2), pcd(:,2));
[h(3),p(3)]=ttest(pcp(:,3), pcd(:,3));

%% edf 3a
clearvars
imped=dlmread('IMPEDANCES_wt_behavior_only_20230104.csv', ',', 1, 0);
% imped(:,14:end)=[]; 
days=imped(:,1); 
% days(125:end)=[]; 
imped(:,1)=[]; 
imped(125:end,:)=[]; 
imped(imped==0)=NaN; 
figure;
subplot(211);
plot(days, imped(:,5), 'ko');
box off; 
xlabel('Time (days post-implantation'); 
ylabel('Impedance (kO)'); 
ylim([0 5]); 
set(gca, 'FontSize', 12); 
set(gcf, 'color', 'w');
subplot(212);
for j=1:size(imped,2)
    i=find(imped(:,j)>0);
    plot(days(i), imped(i,j), 'color', [0.8 0.8 0.8]);
    hold on; 
end
x(:,1)=1:10:numel(days)-5; 
x(:,2)=10:10:numel(days); 
for j=1:size(x,1)
    y(j,:)=nanmean(nanmean(imped(x(j,1):x(j,2),:))); 
    ystd(j,:)=nanstd(nanmean(imped(x(j,1):x(j,2),:)))./sqrt(10);
end
errorbar(mean(x,2),y,ystd, 'k', 'capsize',0); 
ylim([0 5]);
box off; 
ylabel('Impedance'); 
xlabel('Time (days post implantation)'); 
set(gcf, 'color', 'w');  
xlim([0 days(end)]);

%% edf 3b
clearvars
imped=dlmread('IMPEDANCES_wt_behavior_only_20230104.csv', ',', 1, 0);
imped(:,14:end)=[]; 
days=imped(:,1); 
days(125:end)=[]; 
imped(:,1)=[]; 
imped(125:end,:)=[]; 
imped(imped==0)=NaN; 
for j=1:size(imped,2)
    i=find(imped(:,j)>0);
    ii=find(days(i)>=30, 1, 'first');
    y(j,:)=[imped(1,j) imped(i(ii),j)];  
    vals(j,:)=i(ii); 
end
% plot
figure; 
plot([1 2], y, 'color', [0.8 0.8 0.8]); 
hold on; 
errorbar(0.75, mean(y(:,1)), std(y(:,1)), 'k.', 'markersize',20, 'capsize',0); 
errorbar(2.25, mean(y(:,2)), std(y(:,2)), 'k.', 'markersize',20, 'capsize',0); 
set(gcf, 'color', 'w'); 
set(gca, 'fontsize', 12,'yscale','log'); 
xlim([0.5 2.5]); 
ylim([0 10]); 
ylabel('Impedance')
box off; 
% stats 
[h,p]=ttest(y(:,1), y(:,2)); 
%% edf 3d
clear stimfiles baselinefiles vitals
baselinefiles={'vn69_007_baseline5_1hz.csv','vn67_109_baseline5_5hz.csv'};
stimfiles={'vn69_008_stim3_1hz.csv','vn67_108_stim4_5hz.csv'};
for j=1:size(stimfiles,2)
    clear shr ssp sbr bbr bhr bsp baseline stim
    stim=dlmread(stimfiles{j},',',3,0);
    baseline=dlmread(baselinefiles{j},',',3,0);
    clear todel
    todel=find(stim(:,4)>1);
    shr=stim(:,6);
    shr(todel)=[];
    clear todel
    todel=find(baseline(:,4)>1);
    bhr=baseline(:,6);
    bhr(todel)=[];
    vitals(j).shr=shr;
    vitals(j).bhr=bhr;
end

figure;
for j=1:size(stimfiles,2)
    subplot(2,1,j);
    violin({vitals(j).shr vitals(j).bhr});
    box off;
    hold on; 
    plotSpread({vitals(j).shr vitals(j).bhr});
    grid on; 
end
set(gcf,'color', 'w');
%% edf 3e
close all
clearvars; 
stim='atr17_005_stim2_5hz.csv';
s=dlmread(stim,',',3,0);
x=-20:0.2:200;
y=s(103:end-33,6);
figure; 
plot(x,y,'k');
hold on; 
plot([0 200], [450 450],'b'); 
box off; 
set(gcf,'color','w'); 
ylim([380 450]); 
xlim([-20 200]);

%% edf 3f
close all
clearvars 
baselinefiles={'km2_106_baseline4_1hz.csv','km5_112_baseline5_1hz.csv','vn55_111_baseline6_1hz.csv',...
'vn54_110_baseline7_1hz.csv','vn63_103_baseline2_1hz.csv','vn62_007_baseline4_5hz.csv',...
'vn64_013_baseline8_1hz.csv','atr15_011_baseline6_5hz.csv','atr17_004_baseline3_5hz.csv',...
'atr19_004_baseline2_5hz.csv'};
stimfiles={'km2_103_stim1_1hz.csv','km5_111_stim7_1hz.csv','vn55_110_stim5_1hz.csv',...
'vn54_109_stim3_1hz.csv','vn63_102_stim1_1hz.csv','vn62_008_stim4_5hz.csv',...
'vn64_012_stim5_1hz.csv','atr15_012_stim6_5hz.csv','atr17_005_stim2_5hz.csv',...
'atr19_004_stim3_1.0mA_5hz.csv'};
title_labels={'exp 1','exp 2','exp 3', 'exp 4', 'exp 5', 'sham 1', 'sham 2', 'exp 6', 'exp 7', 'sham 3'};
   

for j=1:10
    clear stim baseline
    stim=dlmread(stimfiles{j},',',3,0);
    baseline=dlmread(baselinefiles{j},',',3,0);
    clear todel
    todel=find(stim(:,4)>5);
    shr=stim(:,6);
    shr(todel)=[];
    clear todel
    todel=find(baseline(:,4)>5);
    bhr=baseline(:,6);
    bhr(todel)=[];
    vitals(j).shr=shr;
    vitals(j).bhr=bhr;
end
vitals(10).shr(800:end)=[]; % delete end sequence based on notes about sensor placement
figure;
for j=1:10
    subplot(2,5,j);
    violin({vitals(j).shr vitals(j).bhr});
    box off;
    hold on; 
    plotSpread({vitals(j).shr vitals(j).bhr});
    grid on; 
    legend off; 
    title(title_labels{j}); 
end
set(gcf,'color', 'w');

for j=1:10
    vitals(j).p=ranksum(vitals(j).shr, vitals(j).bhr, 'tail', 'left');
end

%% edf 4a
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
shamind=1:1:10; 
expind=11:1:17;
for j=1:38
    days_s1(j,:)=BEHAVIOR(j).s1(2);
end
vals.days_s1=days_s1;
for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end
figure;
violin({vals.days_s1(sii), vals.days_s1(eii)});
hold on;
plotSpread({vals.days_s1(sii), vals.days_s1(eii)});
grid on;box off;legend off;
ylabel('Days in stage 1');
ylim([0 32]); 
set(gcf,'color', 'w'); 
% stats
days1_p=ranksum(vals.days_s1(sii), vals.days_s1(eii));

%% edf 4b
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
for j=1:38
    BEHAVIOR(j).nums3=numel(find([BEHAVIOR(j).d(:).numt]==9));
    BEHAVIOR(j).nums3=BEHAVIOR(j).nums3+size(vnsANALYSIS(si(j)).noVNSdata,2);
end
shamind=1:1:10; 
expind=11:1:17;
vals.days_s3=[BEHAVIOR(:).nums3]';
for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end
figure;
violin({vals.days_s3(sii), vals.days_s3(eii)});
hold on;
plotSpread({vals.days_s3(sii), vals.days_s3(eii)});
grid on;box off;legend off;
ylabel('Days in stage 3');
set(gcf,'color', 'w'); 
% stats
days3_p=ranksum(vals.days_s3(sii), vals.days_s3(eii));

%% edf 4c
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
shamind=1:1:10; 
expind=11:1:17;
for j=1:38
    rr=[];
    ind=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(ind)
        rr=[rr; BEHAVIOR(j).d(ind(k)).totchoice./size(BEHAVIOR(j).d(ind(k)).data,1)];
    end
    for k=1:size(vnsANALYSIS(si(j)).noVNSdata,2)
        rr=[rr;vnsANALYSIS(si(j)).noVNSdata(k).D.totchoice./size(vnsANALYSIS(si(j)).noVNSdata(k).D.data,1)];
    end
    responserate(j,:)=mean(rr(end-2:end));
end
vals.responserate=responserate;
for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end
figure;
violin({vals.responserate(sii), vals.responserate(eii)});
hold on;
plotSpread({vals.responserate(sii), vals.responserate(eii)});
grid on;box off;legend off;
ylabel('Response rate');
set(gcf,'color', 'w'); 
% stats
rr_p=ranksum(vals.responserate(sii), vals.responserate(eii));

%% edf 4d
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end

[si,li]=find(compind==1);
shamind=1:1:10; 
expind=11:1:17;

for j=1:38
    days_s1(j,:)=BEHAVIOR(j).s1(2);
    pc=[];
    ind=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(ind)
        pc=[pc; BEHAVIOR(j).d(ind(k)).totcorr./size(BEHAVIOR(j).d(ind(k)).data,1)];
    end
    for k=1:size(vnsANALYSIS(si(j)).noVNSdata,2)
        pc=[pc;vnsANALYSIS(si(j)).noVNSdata(k).D.totcorr./size(vnsANALYSIS(si(j)).noVNSdata(k).D.data,1)];
    end
    [~,mi]=max(pc);
    if mi==numel(pc)
        percentcorrect(j,:)=mean(pc(mi-2:1:mi));
    elseif mi==1
        percentcorrect(j,:)=mean(pc(mi:1:mi+2));
    else
        percentcorrect(j,:)=mean(pc(mi-1:1:mi+1));
    end
end
vals.max_percentcorrect=percentcorrect;

for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end
figure; 
violin({vals.max_percentcorrect(sii), vals.max_percentcorrect(eii)});
hold on;
plotSpread({vals.max_percentcorrect(sii), vals.max_percentcorrect(eii)});
grid on;box off;legend off;
ylabel('Max percent correct');
set(gcf,'color','w');
% stats
p=ranksum(vals.max_percentcorrect(sii), vals.max_percentcorrect(eii));

%% edf 4e
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
ind=[37,38,24,3,16,20,21,34,36,4,2,22,23,33,32,35,1];
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,~]=find(compind==1);

all=nan(38,41); 
smoothed=nan(38,40); 
all_slope=nan(38,40); 
for i=1:38
    clear pleft cn pc pcf pleftnorm s3i
    s3i=find([BEHAVIOR(i).d(:).numt]==9);
    for k=1:size(s3i,2)
        pc(k,:)=BEHAVIOR(i).d(s3i(k)).pcorr;
    end
    for k=1:size(vnsANALYSIS(si(i)).noVNSdata,2)
        pc=[pc; vnsANALYSIS(si(i)).noVNSdata(k).pcorrall];
    end
    all(i,1:size(pc,1))=pc;
    for j=2:39
        smoothed(i,j-1)=nanmean(all(i,j-1:j+1));
    end
    for j=2:39
        clear allfit qfit hfit ofit
        vals(i).all(:,j-1)=smoothed(i,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(i,j-1:j+1),1); 
        all_slope(i,j-1)=allfit(1); 
    end
end

for j=1:38
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    perf_all(j,:)=[smoothed(j,1), smoothed(j,val_all(1)), smoothed(j,val_all(2))];
end
combined=perf_all(ind,:); 
figure;
plot(combined(1:10,:)','--', 'color', [0.8 0.8 0.8]);
hold on;
errorbar(1:1:3,mean(combined(1:10,:)),std(combined(1:10,:))./sqrt(10),'k--', 'linewidth',2,'capsize',0);
plot(combined(11:end,:)', 'color', [0.8 0.8 0.8]);
errorbar(1:1:3,mean(combined(11:end,:)),std(combined(11:end,:))./sqrt(7), 'k', 'linewidth',2,'capsize',0);
box off;
set(gcf,'color','w'); xlim([0.5 3.5]);

[h1,p1]=ttest2(combined(1:10,1), combined(11:end,1));
[h2,p2]=ttest2(combined(1:10,2), combined(11:end,2));
[h3,p3]=ttest2(combined(1:10,3), combined(11:end,3));



%% edf 4f
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end

[si,~]=find(compind==1);
shamind=1:1:10; 
expind=11:1:17;

for j=1:38
    pl=[];
    pc=[];
    ind=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(ind)
        pl=[pl; BEHAVIOR(j).d(ind(k)).rawcorr'./BEHAVIOR(j).d(ind(k)).ttot'];
        pc=[pc; BEHAVIOR(j).d(ind(k)).totcorr./size(BEHAVIOR(j).d(ind(k)).data,1)];
    end
    for k=1:size(vnsANALYSIS(si(j)).noVNSdata,2)
        pl=[pl; vnsANALYSIS(si(j)).noVNSdata(k).D.rawcorr'./vnsANALYSIS(si(j)).noVNSdata(k).D.ttot'];
        pc=[pc;vnsANALYSIS(si(j)).noVNSdata(k).D.totcorr./size(vnsANALYSIS(si(j)).noVNSdata(k).D.data,1)];
    end
    [~,mi]=max(pc);
    if mi==size(pl,1)
        percentleft(j,:)=mean(pl(mi-2:1:mi,:));
    elseif mi==1
        percentleft(j,:)=mean(pl(mi:1:mi+2,:));
    else
        percentleft(j,:)=mean(pl(mi-1:1:mi+1,:));
    end
end
percentleft=[1-percentleft(:,1:4) percentleft(:,5) 1-percentleft(:,6:end)];

for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end
%plot 
figure;
subplot(121);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],percentleft(sii,:),'color', [0.8 0.8 0.8]);
hold on;
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],mean(percentleft(sii,:)),'k','linewidth',2);
subplot(122);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],percentleft(eii,:),'color', [0.8 0.8 0.8]);
hold on;
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],mean(percentleft(eii,:)),'k','linewidth',2);
% stats for percent reported center
pl=[percentleft(sii,:); percentleft(eii,:)];
plr=reshape(pl,[numel(pl) 1]);
plr(1:7,2)=1;
plr(1:17153,2)=1;
plr(:,2)=0;
plr(1:17:153,2)=1;
plr(2:17:153,2)=1;
plr(3:17:153,2)=1;
plr(4:17:153,2)=1;
plr(5:17:153,2)=1;
plr(6:17:153,2)=1;
plr(7:17:153,2)=1;
plr(8:17:153,2)=2;
plr(9:17:153,2)=2;
plr(10:17:153,2)=2;
plr(11:17:153,2)=2;
plr(12:17:153,2)=2;
plr(13:17:153,2)=2;
plr(14:17:153,2)=2;
plr(15:17:153,2)=2;
plr(16:17:153,2)=2;
plr(17:17:153,2)=2;
x=1:17:153;
x(2,:)=17:17:153;
for j=1:9
    plr(x(1,j):x(2,j),3)=j;
end
plr(154:end,:)=[];
[~,~,stats]=anovan(plr(:,1),{plr(:,2), plr(:,3)});
[results,~,~,gnames] = multcompare(stats, 'dimension',[1 2]);

%% edf 4g
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,~]=find(compind==1);
pcorr=[BEHAVIOR(1).d(:).pcorr]';
pcorr=[pcorr;[vnsANALYSIS(si(1)).noVNSdata(:).pcorrall]']; 
pcorr=[pcorr; [vnsANALYSIS(si(1)).VNSdata(:).pcorrall]'];
figure; 
plot(pcorr,'k');
box off; 
set(gcf,'color','w'); 

%% edf 4h
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
for j=1:numani
    pcorr(j,1)=mean([BEHAVIOR(j).d(end-3:end).pcorr]);
    pcorr(j,2)=mean([vnsANALYSIS(si(j)).noVNSdata(:).pcorrall]);
    [~,pval(j,:)]=ttest2([BEHAVIOR(j).d(end-3:end).pcorr], [vnsANALYSIS(si(j)).noVNSdata(:).pcorrall], 'tail', 'left');
end
for j=11:17
    eii(j-10,:)=find(si==j);
end
for j=1:10
    sii(j,:)=find(si==j);
end
y=(pcorr(eii,2)-pcorr(eii,1)).*100;
ys=(pcorr(sii,2)-pcorr(sii,1)).*100;
figure;
plotSpread({y ys}, 'distributionMarkers', 'o', 'distributionColors', 'k');
hold on;
errorbar(0.75, mean(y), std(y)./sqrt(7), 'k.', 'markersize',30, 'capsize', 0);
errorbar(2.25, mean(ys), std(ys)./sqrt(10), 'k.', 'markersize',30, 'capsize', 0);
ylim([-15 15])
ylabel('change in performance');
% stats
[h,p]=ttest2(y,ys);

%% EDF4i
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');
ind=[37,38,24,3,16,20,21,34,36,4,2,22,23,33,32,35,1];
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
for j=1:numani
    clear pc_pre pc_nv
    for k=1:3
        pc_pre(k,1)=mean([BEHAVIOR(j).d(end-(k-1)).totcorr]./[size(BEHAVIOR(j).d(end-(k-1)).data,1)]);
    end
    for k=1:3%size(vnsANALYSIS(si(j)).noVNSdata(:),2)
        pc_nv(k,:)=mean([vnsANALYSIS(si(j)).noVNSdata(end-(k-1)).D.totcorr]./[size(vnsANALYSIS(si(j)).noVNSdata(end-(k-1)).D.data,1)]);
    end
    pcorr(j,:)=[nanmean(pc_pre) nanmean(pc_nv)]; 
end 


for i=1:17
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totcorr./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur(k-17)=vnsANALYSIS(i).VNSdata(k).D.totcorr./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
    end
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
%     [~,pvalue(i)]=ttest(pre',dur');
end

combined=[pcorr(ind,:) PCORR_preDur(:,2)];
figure; 
plot(combined(1:10,:)','--', 'color', [0.8 0.8 0.8]);
hold on;  
errorbar(1:1:3,mean(combined(1:10,:)),std(combined(1:10,:))./sqrt(10),'k--', 'linewidth',2,'capsize',0);
plot(combined(11:end,:)', 'color', [0.8 0.8 0.8]); 
errorbar(1:1:3,mean(combined(11:end,:)),std(combined(11:end,:))./sqrt(7), 'k', 'linewidth',2,'capsize',0); 

[h1,p1]=ttest2(combined(1:10,1), combined(11:end,1));
[h2,p2]=ttest2(combined(1:10,2), combined(11:end,2));
[h3,p3]=ttest2(combined(1:10,3), combined(11:end,3));

%% EDF 4j
clearvars; 
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
for j=1:numani
    s3=numel(find([BEHAVIOR(li(j)).d(:).numt]==9));
    s3p=size(vnsANALYSIS(si(j)).noVNSdata,2);
    days_stage3(j,:)=s3+s3p;
end
 
indorder=[37,38,24,3,16,20,21,34,36,4,2,22,23,33,32,35,1];
ds3=days_stage3(indorder); 

for i=1:17
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totcorr./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur(k-17)=vnsANALYSIS(i).VNSdata(k).D.totcorr./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
    end
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
    [~,pvalue(i)]=ttest(pre',dur', 'tail', 'left');
end
PCORR_preDur=PCORR_preDur*100; 
PCORR_preDur(:,3)=PCORR_preDur(:,2)-PCORR_preDur(:,1); 

shamind=1:1:10;
expind=11:1:17;
figure; 
plot(ds3(shamind), PCORR_preDur(shamind,3),'ko','markersize',8); 
hold on; 
plot(ds3(expind), PCORR_preDur(expind,3),'k.','markersize',20); 
box off; 
set(gcf, 'color', 'w'); 
xlim([9 41]); 
[Rs,ps]=corrcoef(ds3(shamind), PCORR_preDur(shamind,3)); 
[Re,pe]=corrcoef(ds3(expind), PCORR_preDur(expind,3)); 

%% EDF 4k
clearvars 
load('ALL_VNS_BEHAVIOR.mat');  

for i=1:17
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totcorr./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur(k-17)=vnsANALYSIS(i).VNSdata(k).D.totcorr./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
    end
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
    [~,pvalue(i)]=ttest(pre',dur');
end
PCORR_preDur=PCORR_preDur*100; 
PCORR_preDur(:,3)=PCORR_preDur(:,2)-PCORR_preDur(:,1); 
shamind=1:1:10;
expind=11:1:17;
figure; 
plot(PCORR_preDur(shamind, 1), PCORR_preDur(shamind, 3),'ko','markersize',8);
hold on; 
plot(PCORR_preDur(expind, 1), PCORR_preDur(expind, 3),'k.','markersize',20);
box off; 
set(gcf, 'color', 'w'); 
[Rs,ps]=corrcoef(PCORR_preDur(shamind, 1), PCORR_preDur(shamind,3)); 
[Re,pe]=corrcoef(PCORR_preDur(expind, 1), PCORR_preDur(expind,3)); 

%% edf 5a
clearvars
load('ALL_VNS_BEHAVIOR.mat');
PCORR=nan(17,27);
for i=1:17
    clear x
    x=7:-1:(6-size(vnsANALYSIS(i).noVNSdata,2)+1);
    for k=0:size(vnsANALYSIS(i).noVNSdata,2)-1
        PCORR(i,x(k+1))=vnsANALYSIS(i).noVNSdata(end-k).D.totcorr./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
    end
    for k=1:size(vnsANALYSIS(i).VNSdata,2)
        PCORR(i,k+7)=vnsANALYSIS(i).VNSdata(k).D.totcorr./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
    end
end
for j=1:6
    smoothedPCORR(:,j)=nanmean(PCORR(:,j:j+1),2);
end
for j=8:26
    smoothedPCORR(:,j-1)=nanmean(PCORR(:,j:j+1),2);
end
normsmoothedPCORR=(smoothedPCORR-nanmean(smoothedPCORR(:,1:6),2));
sham=normsmoothedPCORR(1:10,:); 
exp=normsmoothedPCORR(11:end,:); 
smv=max(sham(:,7:end)');
emv=max(exp(:,7:end)');
[~,smi]=sort(smv,'descend');
[~,emi]=sort(emv,'descend');

figure;
subplot(211); 
imagesc(exp(emi,:)); 
hold on; 
plot([6.5 6.5], [0.5 10.5],'k--');
colormap(redblue); 
caxis([-.25 .25]);
set(gca,'fontsize',12,'xtick',7:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Animal #');

subplot(212); 
imagesc(sham(smi,:)); 
hold on; 
plot([6.5 6.5], [0.5 10.5],'k--');
colormap(redblue); 
caxis([-.25 .25]);
set(gca,'fontsize',12,'xtick',7:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Animal #');
set(gcf,'color','w');
xlabel('Days of stimulation');

%% edf 5b
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:17
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totchoice./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur(k-17)=vnsANALYSIS(i).VNSdata(k).D.totchoice./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
    end
    RR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
end
RR_preDur=RR_preDur*100; 
RR_preDur(:,3)=RR_preDur(:,2)-RR_preDur(:,1);
shamind=1:1:10;
expind=11:1:17;
% plot
figure; 
plotSpread({RR_preDur(expind,3), RR_preDur(shamind,3)}); 
hold on; 
errorbar([0.75 2.25], [mean(RR_preDur(expind,3)) mean(RR_preDur(shamind,3))], [std(RR_preDur(expind,3))/sqrt(7) std(RR_preDur(shamind,3))/sqrt(10)],'.'); 
% stats
[~,p]=ttest2(RR_preDur(expind,3), RR_preDur(shamind,3));

%% edf 5c
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:17
    pre=nan(3,9);
    dur=nan(3,9);
    for k=0:2
        pre(k+1,:)=vnsANALYSIS(i).noVNSdata(end-k).D.tchoice./vnsANALYSIS(i).noVNSdata(end-k).D.ttot;
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur(k-17,:)=vnsANALYSIS(i).VNSdata(k).D.tchoice./vnsANALYSIS(i).VNSdata(k).D.ttot;
    end
    RR_pre(i,:)=nanmean(pre);
    RR_dur(i,:)=nanmean(dur);
end
expind=11:1:17;
%
figure;
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], RR_dur(expind,:),'b'); hold on;
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], RR_pre(expind,:),'color',[0.8 0.8 0.8]); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(RR_dur(expind,:)),'b', 'linewidth',2); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(RR_pre(expind,:)),'k', 'linewidth',2); 
set(gcf,'color','w'); 
box off;
%stats
g(1:7,:)=1;
g(8:14,:)=2;
group=[];
groupg=[];
res=[];
for j=1:9
    group=[group;g];
    groupg=[groupg;ones(14,1)*j];
    res=[res;RR_pre(expind,j);RR_dur(expind,j)];
end
[~,~,stats]=anovan(res,{group, groupg});
[c,~,~,gnames] = multcompare(stats,'dimension',[1 2]);

%% edf 5d
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:17
    pre=nan(3,1);
    dur=nan(3,1);
    pre_nr=nan(3,1);
    dur_nr=nan(3,1);
    for k=0:2
        pre_nr(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totcorr./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).pcorrall;
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur_nr(k-17)=vnsANALYSIS(i).VNSdata(k).D.totcorr./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
        dur(k-17)=vnsANALYSIS(i).VNSdata(k).pcorrall;
    end
    PCORR_preDur_nr(i,:)=[nanmean(pre_nr) nanmean(dur_nr)];
    [~,pvalue_nr(i)]=ttest(pre_nr',dur_nr');
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
    [~,pvalue(i)]=ttest(pre',dur');
end
PCORR_preDur=PCORR_preDur*100; 
PCORR_preDur_nr=PCORR_preDur_nr*100; 
expind=11:1:17;
% plot
figure; 
plot([1 2],PCORR_preDur(expind,[1 2]),'color',[0.8 0.8 0.8], 'linewidth',1); hold on;
plot([0.75 2.25],nanmean(PCORR_preDur(expind,[1 2])),'k.','markersize',20);
plot([3 4],PCORR_preDur_nr(expind,[1 2]),'color',[0.8 0.8 0.8], 'linewidth',1); hold on;
plot([2.75 4.25],nanmean(PCORR_preDur_nr(expind,[1 2])),'ko','markersize',8);
box off; 
xlim([0.5 4.5]);
ylim([20 100]);
set(gcf,'color','w');
% stats
[~,expp]=ttest(PCORR_preDur(expind,1), PCORR_preDur(expind,2)); 
[~,expp_nr]=ttest(PCORR_preDur_nr(expind,1), PCORR_preDur_nr(expind,2)); 

%% edf 5e
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:17
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totchoice./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur(k-17)=vnsANALYSIS(i).VNSdata(k).D.totchoice./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
    end
    RR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
end
RR_preDur=RR_preDur*100; 
RR_preDur(:,3)=RR_preDur(:,2)-RR_preDur(:,1);
shamind=1:1:10;
shamind_low=5:1:7;
shamind_med=1:1:4;
shamind_hi=8:1:10;
% plot
figure; 
plotSpread({RR_preDur(shamind_low,3), RR_preDur(shamind_med,3),RR_preDur(shamind_hi,3)}); 
box off; 
set(gcf,'color','w');
% stats
[~,~,stats]=anova1(RR_preDur(shamind,3),[1;1;1;1;2;2;2;3;3;3]);
[c,~,~,gnames] = multcompare(stats);

%% edf 5f
clearvars;
load('ALL_VNS_BEHAVIOR.mat');
figure;
x=[-1.5 -1 -.5 -.25 0 .25 .5 1 1.5];
ei=11:17; 
si=1:10;
line={'--','-'};
for j=1:17
    clear tcorrp tcorrd
    for k=0:2
        tcorrp(k+1,:)=vnsANALYSIS(j).noVNSdata(end-k).D.rawcorr./vnsANALYSIS(j).noVNSdata(end-k).D.ttot;
        tcorrd(k+1,:)=vnsANALYSIS(j).VNSdata(end-k).D.rawcorr./vnsANALYSIS(j).VNSdata(end-k).D.ttot;
    end
    vals(j).tcorr=[nanmean(tcorrp); nanmean(tcorrd)];
    vals(j).prcent=[1-vals(j).tcorr(:,1:4),vals(j).tcorr(:,5),1-vals(j).tcorr(:,6:end)];
    subplot(4,5,j);
    if j<=10
        plot(x,vals(j).prcent(1,:),'k','linestyle',line{1},'linewidth',2); hold on;
        plot(x,vals(j).prcent(2,:),'linestyle',line{1},'color',[68 104 204]./255,'linewidth',2); 
        box off; 
        ylim([0 1]);
        xlim([-1.75 1.75]);
        set(gca, 'fontsize',12);
    else
        plot(x,vals(j).prcent(1,:),'k','linestyle',line{2},'linewidth',2); hold on;
        plot(x,vals(j).prcent(2,:),'linestyle',line{2},'color',[68 104 204]./255,'linewidth',2); 
        box off; 
        ylim([0 1]);
        xlim([-1.75 1.75]);
        set(gca, 'fontsize',12);
    end
end
set(gcf, 'color','w');


%% edf 5g
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
halfoct=nan(17,23); 
ii=[3 2 1];
for i=1:17
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(ii(k+1),:)=[vnsANALYSIS(i).noVNSdata(end-k).D.rawcorr]./[vnsANALYSIS(i).noVNSdata(end-k).D.ttot];
    end
    pleft=[1-pc(:,1:4) pc(:,5) 1-pc(:,6:end)];
    clear pc
    for k=1:size(vnsANALYSIS(i).VNSdata,2)
        pc(k,:)=[vnsANALYSIS(i).VNSdata(k).D.rawcorr]./[vnsANALYSIS(i).VNSdata(k).D.ttot]; 
    end
    pleft=[pleft; 1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        oneoct(i,k)=nanmean(pleftnorm(k,[2 8]));
    end
end
shamind=1:1:10; 
expind=11:1:17; 
oneoct=oneoct*100; 
oneoct_ave=[nanmean(oneoct(:,1:3),2) nanmean(oneoct(:,end-2:end),2)];
clearvars -except oneoct_ave shamind expind
% plot
figure; 
plot([1 2], oneoct_ave(expind,:), 'color', [0.8 0.8 0.8]); hold on; 
plot([0.75 2.25], mean(oneoct_ave(expind,:)),'.', 'markersize',20); 
plot([3 4], oneoct_ave(shamind,:), '--','color', [0.8 0.8 0.8]);
plot([2.75 4.25], mean(oneoct_ave(shamind,:)), 'o','markersize',8);
box off; 
set(gcf,'color','w'); 
ylim([0 100]); 
xlim([0.5 4.5]);
%stats
[~,p_exp]=ttest(oneoct_ave(expind,1),oneoct_ave(expind,2));
[~,p_sham]=ttest(oneoct_ave(shamind,1),oneoct_ave(shamind,2));

%% edf 5h
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
halfoct=nan(17,23); 
ii=[3 2 1];
for i=1:17
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(ii(k+1),:)=[vnsANALYSIS(i).noVNSdata(end-k).D.rawcorr]./[vnsANALYSIS(i).noVNSdata(end-k).D.ttot];
    end
    pleft=[1-pc(:,1:4) pc(:,5) 1-pc(:,6:end)];
    clear pc
    for k=1:size(vnsANALYSIS(i).VNSdata,2)
        pc(k,:)=[vnsANALYSIS(i).VNSdata(k).D.rawcorr]./[vnsANALYSIS(i).VNSdata(k).D.ttot]; 
    end
    pleft=[pleft; 1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        oneoct(i,k)=nanmean(pleftnorm(k,[2 8]));
    end
end
shamind=1:1:10; 
expind=11:1:17; 
oneoct=oneoct*100; 
oneoct_ave=[nanmean(oneoct(:,1:3),2) nanmean(oneoct(:,end-2:end),2)];
oneoct_ave(:,3)=oneoct_ave(:,2)-oneoct_ave(:,1); 

clearvars -except oneoct_ave shamind expind
% plot
figure;
plotSpread({oneoct_ave(expind,3),oneoct_ave(shamind,3)},'distributionmarkers', {'.','o'});
xlim([0.5 2.5]);
% ylim([-60 40]);
set(gcf,'color','w')
box off;
%stats
[~,pval_oct]=ttest2(oneoct_ave(expind,3), oneoct_ave(shamind,3));

%% edf 5i 
clearvars
load('ALL_VNS_BEHAVIOR.mat');
PCORR=nan(17,27);
for i=1:17   
    x=7:-1:(6-size(vnsANALYSIS(i).noVNSdata,2)+1);
    for k=0:size(vnsANALYSIS(i).noVNSdata,2)-1
        clear x1 x2 corr vals
        x1=vnsANALYSIS(i).noVNSdata(end-k).IND(1,1);
        x2=vnsANALYSIS(i).noVNSdata(end-k).IND(1,2);
        vals=vnsANALYSIS(i).noVNSdata(end-k).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2));  
        PCORR(i,x(k+1))=corr./(x2-x1+1);
    end
    for k=1:size(vnsANALYSIS(i).VNSdata,2)    
        clear x1 x2 corr vals
        x1=vnsANALYSIS(i).VNSdata(k).IND(1,1);
        x2=vnsANALYSIS(i).VNSdata(k).IND(1,2);
        vals=vnsANALYSIS(i).VNSdata(k).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        PCORR(i,k+7)=corr./(x2-x1+1);   
    end
end
for j=1:6
    smoothedPCORR(:,j)=nanmean(PCORR(:,j:j+1),2);
end
for j=8:26
    smoothedPCORR(:,j-1)=nanmean(PCORR(:,j:j+1),2);
end
normsmoothedPCORR=(smoothedPCORR-nanmean(smoothedPCORR(:,1:6),2));
sham=normsmoothedPCORR(1:10,:); 
exp=normsmoothedPCORR(11:end,:); 

smv=max(sham(:,7:end)');
emv=max(exp(:,7:end)');
[~,smi]=sort(smv,'descend');
[~,emi]=sort(emv,'descend');

figure;
subplot(211); 
imagesc(exp(emi,:)); 
hold on; 
plot([6.5 6.5], [0.5 10.5],'k--');
colormap(redblue); 
caxis([-.25 .25]);
set(gca,'fontsize',12,'xtick',7:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Animal #');

subplot(212); 
imagesc(sham(smi,:)); 
hold on; 
plot([6.5 6.5], [0.5 10.5],'k--');
colormap(redblue); 
caxis([-.25 .25]);
set(gca,'fontsize',12,'xtick',7:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Animal #');
set(gcf,'color','w');
xlabel('Days of stimulation');




%% edf 6a
run('roiMatchPub.m')
% load data file (ROIs_acrossAllSessions.mat)
% press auto-detect 
%% edf 6b
clearvars
compositeROIs = [];
load('EXAMPLE_ROI_MATCH.mat');
combinedcorrs=[];
for fi=1:size(roiMatchGlobal,2)
    clear rois
    for iRoi = 1:size(roiMatchGlobal(fi).data.allSessionMapping,1)
        cellIDs = roiMatchGlobal(fi).data.allSessionMapping(iRoi,:);
        for iExp = 1:length(roiMatchGlobal(fi).data.rois)
            roiBounds = bwboundaries(roiMatchGlobal(fi).data.rois{iExp}.roiMapRegistered==cellIDs(iExp));
            Top = min(roiBounds{1}(:,1));
            Bottom = max(roiBounds{1}(:,1));
            Left = min(roiBounds{1}(:,2));
            Right = max(roiBounds{1}(:,2));
            cellImage = imresize(roiMatchGlobal(fi).data.rois{iExp}.meanFrameRegistered(Top:Bottom,Left:Right),[20 20]);
            I2 = cellImage - min(cellImage(:));
            cellImage = I2/max(I2(:));
            rois(iRoi,iExp).vals=cellImage;
        end
    end
    for j=1:size(rois,1)
        combo=[];
        for k=1:size(rois,2)
            rois(j,k).revals=reshape(rois(j,k).vals,numel(rois(j,k).vals),1); 
            combo=[combo rois(j,k).revals];
        end
        [corrs(fi).corrs(j).R,corrs(fi).corrs(j).p]=corrcoef(combo);
    end
    sessnum=size(rois,2);
    x=[];
    y=[];
    for sn=1:sessnum
        clear toadd;
        toadd=sn+1:1:sessnum;
        x=[x toadd];
        y=[y ones(size(toadd))*sn];
    end
    for j=1:size(rois,1)
        clear vals
        for k=1:size(x,2)
            vals(k)=corrs(fi).corrs(j).R(x(k),y(k));
        end
        corrs(fi).corrs(j).mean=nanmean(abs(vals));
    end
    combinedcorrs=[combinedcorrs; [corrs(fi).corrs.mean]' ones(j,1)*fi];
end

for j=1:7
    clear ind
    ind=find(combinedcorrs(:,2)==j);
    corrplot{j,1}=combinedcorrs(ind);
    corrplot{j,2}=[nanmean(corrplot{j,1}) nanstd(corrplot{j,1})] ;
end
figure; plotSpread(corrplot)
set(gcf,'color','w');
%% edf 7a
clearvars;
load('ALL_PHOTOMETRY.mat'); 
means=[];
for i=1:size(data_vns,2)
    sr=round(data_vns(i).samprate);
    for j=1:20
        clear F0 F df
        F0=mean(data_vns(i).pre(j,end-floor(sr/2):end));
        F=[data_vns(i).pre(j,end-(sr*.5):end) data_vns(i).dur(j,:)];
        df=(F-F0)./F0;
        means=[means; mean(df(1:(sr*.5))) mean(df((sr*.5)+1:(sr)))];
    end
end

figure; 
plot(means(:,1),means(:,2),'k.','markersize',8);
hold on; 
pfit=polyfit(means(:,1),means(:,2), 1);
py=polyval(pfit,[-0.004 0.004]);
plot([-0.004 0.004],py,'r:','linewidth',2);
box off;
ylim([-.04 .04]);
xlim([-0.0002 0.0002])
set(gca,'fontsize',12);
set(gcf,'color','w');
[R,p]=corrcoef(means(:,1),means(:,2));

%% edf 7b
clearvars;
load('ALL_PHOTOMETRY.mat');
means=[];
for i=1:size(data_vns,2)
    sr=round(data_vns(i).samprate);
    for j=1:20
        clear F0 F df
        F0=mean(data_vns(i).pre(j,end-floor(sr/2):end));
        F=[data_vns(i).pre(j,end-(sr*.5):end) data_vns(i).dur(j,:)];
        df=(F-F0)./F0;
        means=[means; mean(df(1:(sr*.5))) mean(df((sr*.5)+1:sr))];
    end
end
hi=find(means(:,1)>0);
li=find(means(:,1)<=0);
figure;
plot([1 2], means(li,:)','color',[0.8 0.8 0.8]);
hold on;
plot([0.75 2.25], mean(means(li,:)),'k.','markersize',20);
plot([3 4], means(hi,:)','color',[0.8 0.8 0.8]);
plot([2.75 4.25], mean(means(hi,:)),'k.','markersize',20);
ylim([-.04 .04]);
set(gca,'fontsize',12);
set(gcf,'color','w');
box off; 
[h,lip]=ttest(means(li,1), means(li,2));
[h,hip]=ttest(means(hi,1), means(hi,2));

%% edf 7g
clearvars
load('ALL_AXON_IMAGING.mat'); 
for j=1:7
    for k=1:5
        if isempty(extracted(j,k).aves)==0
            diffs=mean([extracted(j,k).aves.pmean extracted(j,k).aves.mean],1);
            regionmean(j,k)=diffs(:,2)-diffs(:,1);
        end
    end
end
extracted(regionmean<=0)=[];
prepost=[];
for j=1:size(extracted,2)
    clear ind region regiondf
    prepost=[prepost;extracted(j).aves.pmean, extracted(j).aves.mean];
end
%plot
figure; 
plot(prepost(:,1), prepost(:,2),'k.');
hold on; 
pfit=polyfit(prepost(:,1),prepost(:,2), 1);
py=polyval(pfit,[-0.00004 0.00004]);
plot([-0.00004 0.00004],py,'r:','linewidth',2);
box off;
xlim([-.00001 .00001]);
set(gca,'fontsize',12);
set(gcf,'color','w');
[R,p]=corrcoef(prepost(:,1),prepost(:,2));


%% edf 8b
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
shamind=26:1:32; 
expind=18:1:25;
for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end

for j=1:38
    days_s1(j,:)=BEHAVIOR(j).s1(2);
    pc=[];
    ind=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(ind)
        pc=[pc; BEHAVIOR(j).d(ind(k)).totcorr./BEHAVIOR(j).d(ind(k)).totchoice];
    end
    for k=1:size(vnsANALYSIS(si(j)).noVNSdata,2)
        pc=[pc;BEHAVIOR(j).d(ind(k)).totcorr./BEHAVIOR(j).d(ind(k)).totchoice];
    end
    [~,mi]=max(pc);
    if mi==numel(pc)
        percentcorrect(j,:)=mean(pc(mi-2:1:mi));
    elseif mi==1
        percentcorrect(j,:)=mean(pc(mi:1:mi+2));
    else
        percentcorrect(j,:)=mean(pc(mi-1:1:mi+1));
    end
end
vals.max_percentcorrect=percentcorrect;

for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end
% plot
figure;
violin({vals.max_percentcorrect(sii), vals.max_percentcorrect(eii)});
hold on;
plotSpread({vals.max_percentcorrect(sii), vals.max_percentcorrect(eii)});
grid on;box off;legend off;
ylabel('Max percent correct');
set(gcf,'color','w');
%stats
[~,p]=ttest2(vals.max_percentcorrect(sii), vals.max_percentcorrect(eii));

%% edf 8c
clearvars
load('BEHAVIOR_learning.mat');
load('ALL_VNS_BEHAVIOR.mat'); 
numani=size(BEHAVIOR,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
end
[si,li]=find(compind==1);
shamind=26:1:32; 
expind=18:1:25;
for j=1:38
    pl=[];
    pc=[];
    ind=find([BEHAVIOR(j).d(:).numt]==9);
    for k=1:numel(ind)
        pl=[pl; BEHAVIOR(j).d(ind(k)).rawcorr'./BEHAVIOR(j).d(ind(k)).ttot'];
        pc=[pc; BEHAVIOR(j).d(ind(k)).totcorr./size(BEHAVIOR(j).d(ind(k)).data,1)];
    end
    for k=1:size(vnsANALYSIS(si(j)).noVNSdata,2)
        pl=[pl; vnsANALYSIS(si(j)).noVNSdata(k).D.rawcorr'./vnsANALYSIS(si(j)).noVNSdata(k).D.ttot'];
        pc=[pc;vnsANALYSIS(si(j)).noVNSdata(k).D.totcorr./size(vnsANALYSIS(si(j)).noVNSdata(k).D.data,1)];
    end
    [~,mi]=max(pc);
    if mi==size(pl,1)
        percentleft(j,:)=mean(pl(mi-2:1:mi,:));
    elseif mi==1
        percentleft(j,:)=mean(pl(mi:1:mi+2,:));
    else
        percentleft(j,:)=mean(pl(mi-1:1:mi+1,:));
    end
end
percentleft=[1-percentleft(:,1:4) percentleft(:,5) 1-percentleft(:,6:end)];

for j=1:numel(shamind)
    sii(j,:)=find(si==shamind(j));
end
for j=1:numel(expind)
    eii(j,:)=find(si==expind(j));
end
%plot 
figure;
subplot(121);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],percentleft(sii,:),'color', [0.8 0.8 0.8]);
hold on;
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],mean(percentleft(sii,:)),'k','linewidth',2);
subplot(122);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],percentleft(eii,:),'color', [0.8 0.8 0.8]);
hold on;
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],mean(percentleft(eii,:)),'k','linewidth',2);

%% edf 8d
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:size(vnsANALYSIS,2)
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totchoice./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
        dur(k+1)=vnsANALYSIS(i).VNSdata(end-k).D.totchoice./size(vnsANALYSIS(i).VNSdata(end-k).D.data,1);
    end
    RR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
end
RR_preDur=RR_preDur*100; 
RR_preDur(:,3)=RR_preDur(:,2)-RR_preDur(:,1);
shamind=26:1:32; 
expind=18:1:25;
% plot
figure; 
plotSpread({RR_preDur(expind,3), RR_preDur(shamind,3)}); 
hold on; 
errorbar([0.75 2.25], [mean(RR_preDur(expind,3)) mean(RR_preDur(shamind,3))], [std(RR_preDur(expind,3))/sqrt(8) std(RR_preDur(shamind,3))/sqrt(7)],'.'); 
set(gcf,'color','w');
% stats
[~,p]=ttest2(RR_preDur(expind,3), RR_preDur(shamind,3));


%% edf 8e
clearvars
load('ALL_VNS_BEHAVIOR.mat');
figure;
x=[-1.5 -1 -.5 -.25 0 .25 .5 1 1.5];
line={'--','-'};
for j=18:32
    clear tcorrp tcorrd rrp rrd
    for k=0:2
        tcorrp(k+1,:)=vnsANALYSIS(j).noVNSdata(end-k).D.rawcorr./vnsANALYSIS(j).noVNSdata(end-k).D.ttot;
        tcorrd(k+1,:)=vnsANALYSIS(j).VNSdata(end-k).D.rawcorr./vnsANALYSIS(j).VNSdata(end-k).D.ttot;
    end
    vals(j-17).tcorr=[nanmean(tcorrp); nanmean(tcorrd)];
    vals(j-17).prcent=[1-vals(j-17).tcorr(:,1:4),vals(j-17).tcorr(:,5),1-vals(j-17).tcorr(:,6:end)];
    subplot(3,5,j-17);
    if j<=25
        plot(x,vals(j-17).prcent(1,:),'k','linestyle',line{2},'linewidth',2); hold on;
        plot(x,vals(j-17).prcent(2,:),'linestyle',line{2},'color',[68 104 204]./255,'linewidth',2); 
        box off; 
        ylim([0 1]);
        xlim([-1.75 1.75]);
        set(gca, 'fontsize',12);
    else
        plot(x,vals(j-17).prcent(1,:),'k','linestyle',line{1},'linewidth',2); hold on;
        plot(x,vals(j-17).prcent(2,:),'linestyle',line{1},'color',[68 104 204]./255,'linewidth',2); 
        box off; 
        ylim([0 1]);
        xlim([-1.75 1.75]);
        set(gca, 'fontsize',12);
    end
end
set(gcf, 'color','w');

%% edf 9c

c1_mv_470=abfload('/Users/katie/Documents/_DATA/_ANALYZED/_VNS/slice data/24312023.abf');
c1_mv_520=abfload('/Users/katie/Documents/_DATA/_ANALYZED/_VNS/slice data/24312024.abf');

figure;
subplot(121);
plot(c1_mv_470(:,1,1),'color', [0.8 0.8 0.8]); hold on; 
plot(c1_mv_470(:,1,2),'color', [0.8 0.8 0.8]);
plot(c1_mv_470(:,1,3),'color', [0.8 0.8 0.8]);
plot([2500 7500], [-50 -50],'b'); 
box off; 
subplot(122);
plot(c1_mv_520(:,1,1),'color', [0.8 0.8 0.8]); hold on; 
plot(c1_mv_520(:,1,2),'color', [0.8 0.8 0.8]);
plot(c1_mv_520(:,1,3),'color', [0.8 0.8 0.8]);
plot([2500 7500], [-50 -50],'y'); 
box off; 

%% edf 9d
clearvars 
close all 
load('slice_data.mat');
figure; 
subplot(121); 
plot(slice.blue','color', [0.8 0.8 0.8]); 
hold on; 
errorbar(1:1:3,mean(slice.blue),std(slice.blue),'.'); 
xlim([0.5 3.5]); 
ylim([-80 0]);
box off; 
set(gcf,'color','w'); 
subplot(122); 
plot(slice.green', 'color', [0.8 0.8 0.8]); 
hold on; 
errorbar(1:1:3,mean(slice.green),std(slice.green),'.'); 
xlim([0.5 3.5]); 
ylim([-80 0]);
box off; 
set(gcf,'color','w');

%% edf 9e 
clearvars 
close all 
load('slice_data.mat');
blue_diff=slice.blue(:,2)-slice.blue(:,1); 
green_diff=slice.green(:,2)-slice.green(:,1); 

figure;
plot([blue_diff green_diff]','color',[0.8 0.8 0.8]);
hold on; 
errorbar([0.75 2.25], mean([blue_diff green_diff]), std([blue_diff green_diff]),'.'); 
ylim([-2 2]); 
xlim([0.5 2.5]); 
box off; set(gcf,'color','w');
[h,p]=ttest(blue_diff, green_diff); 

%% edf 10b
stim=dlmread('H6_003_stim1_5Hz.csv',',',3,0);
baseline=dlmread('H6_002_baseline2_5hz.csv',',',3,0);
bhr=baseline(:,6); 
shr=stim(:,6); 
bhr(1:184)=[];
shr([1:1:122,1176:end])=[];
figure; 
plot(bhr); hold on; plot(shr);

%% edf 10c
baselinefiles={'H2_005_baseline3_5Hz.csv',...
               'H3_011_baseline6_5Hz.csv',...
               'H6_002_baseline2_5hz.csv',...
               'H7_003_baseline2_1hz.csv',...
               'H8_009_baseline5_1hz.csv',...
               'H10_015_baseline9_1hz.csv'};
stimfiles={'H2_004_stim2_5Hz.csv',...
           'H3_010_stim5_5Hz.csv',...
           'H6_003_stim1_5Hz.csv',...
           'H7_004_stim2_1hz.csv',...
           'H8_008_stim4_1hz.csv',...
           'H10_014_stim6_1hz.csv'};
for j=1:6
    clear stim baseline
    stim=dlmread(stimfiles{j},',',3,0);
    baseline=dlmread(baselinefiles{j},',',3,0);
    clear todel
    todel=find(stim(:,4)>5);
    shr=stim(:,6);
    shr(todel)=[];
    clear todel
    todel=find(baseline(:,4)>5);
    bhr=baseline(:,6);
    bhr(todel)=[];
    if j==3
        bhr(1:184)=[];
        shr([1:1:122,1176:end])=[];
    end
    if j==5
        bhr(bhr>655)=[];
    end
    vitals(j).shr=shr;
    vitals(j).bhr=bhr;
end
figure;
for j=1:6
    subplot(2,3,j);
    violin({vitals(j).shr vitals(j).bhr});
    box off;
    hold on; 
    plotSpread({vitals(j).shr vitals(j).bhr});
    grid on; 
    legend off;
end
set(gcf,'color', 'w');
for j=1:6
    vitals(j).p=ranksum(vitals(j).shr, vitals(j).bhr, 'tail', 'left');
end
%% edf 10d
clearvars
load('ALL_VNS_BEHAVIOR.mat');
PCORR=nan(6,25);
ind=[33 34 35 36 37 38];
for i=1:6
    x=5:-1:(4-size(vnsANALYSIS(ind(i)).noVNSdata,2)+1);
    for k=0:size(vnsANALYSIS(ind(i)).noVNSdata,2)-1
        PCORR(i,x(k+1))=vnsANALYSIS(ind(i)).noVNSdata(end-k).D.totcorr./size(vnsANALYSIS(ind(i)).noVNSdata(end-k).D.data,1);
    end
    for k=1:size(vnsANALYSIS(ind(i)).VNSdata,2)
        PCORR(i,k+5)=vnsANALYSIS(ind(i)).VNSdata(k).D.totcorr./size(vnsANALYSIS(ind(i)).VNSdata(k).D.data,1);
    end
end
for j=1:4
    smoothedPCORR(:,j)=nanmean(PCORR(:,j:j+1),2);
end
for j=6:24
    smoothedPCORR(:,j-1)=nanmean(PCORR(:,j:j+1),2);
end
normsmoothedPCORR=(smoothedPCORR-nanmean(smoothedPCORR(:,1:4),2));
mv=max(normsmoothedPCORR(:,5:end)');
[~,mi]=sort(mv,'descend');
figure;
imagesc(normsmoothedPCORR(mi,:)); 
hold on; 
plot([4.5 4.5], [0.5 6.5],'k--');
colormap(redblue); 
caxis([-.25 .25]);
box off; 
ylabel('Animal #');
set(gcf,'color','w');
xlabel('Days of stimulation');

%% edf 10e
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:size(vnsANALYSIS,2)
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totchoice./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
        dur(k+1)=vnsANALYSIS(i).VNSdata(end-k).D.totchoice./size(vnsANALYSIS(i).VNSdata(end-k).D.data,1);
    end
    RR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
end
RR_preDur=RR_preDur*100; 
RR_preDur(:,3)=RR_preDur(:,2)-RR_preDur(:,1);
expind=33:1:38; 
% plot
figure; 
plotSpread(RR_preDur(expind,3)); hold on; 
errorbar(0.75, mean(RR_preDur(expind,3)), std(RR_preDur(expind,3))/sqrt(6),'.','capsize',0); 
box off; 
set(gcf,'color','w');
% stats
[h,p]=ttest(RR_preDur(expind,3));

%% edf 10f
clearvars
load('ALL_VNS_BEHAVIOR.mat');
figure;
x=[-1.5 -1 -.5 -.25 0 .25 .5 1 1.5];
line={'-'};
for j=33:38
    clear tcorrp tcorrd rrp rrd
    for k=0:2
        tcorrp(k+1,:)=vnsANALYSIS(j).noVNSdata(end-k).D.rawcorr./vnsANALYSIS(j).noVNSdata(end-k).D.ttot;
        tcorrd(k+1,:)=vnsANALYSIS(j).VNSdata(end-k).D.rawcorr./vnsANALYSIS(j).VNSdata(end-k).D.ttot;
    end
    vals(j-32).tcorr=[nanmean(tcorrp); nanmean(tcorrd)];
    vals(j-32).prcent=[1-vals(j-32).tcorr(:,1:4),vals(j-32).tcorr(:,5),1-vals(j-32).tcorr(:,6:end)];
    subplot(1,6,j-32);
    plot(x,vals(j-32).prcent(1,:),'k','linewidth',2); hold on;
    plot(x,vals(j-32).prcent(2,:),'color',[68 104 204]./255,'linewidth',2); 
    box off; 
    ylim([0 1]);
    xlim([-1.75 1.75]);
    set(gca, 'fontsize',12);
end
set(gcf, 'color','w');