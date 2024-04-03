% Analysis for Martin, et al (2024)
% Figure 1: stable performance in auditory task 
% Figure 2: long-term influence of VNS (or sham) pairing on task performance 
% Figure 3: acute influence of VNS (or sham) pairing on task performance
% Figure 4: impact of VNS on frequency representation
% Figure 5: VNS-mediated modulation of cholinergic signaling
% Figure 6: cholinergic activation during auditory task
% Figure 7: cholinergic inactivation with VNS during auditory task

%% clear all variables, close all figs
clearvars
close all 
clc
%% figure 1c
clearvars
load('BEHAVIOR_learning.mat');
% example animal is ATR15
y=[BEHAVIOR(1).d(:).pcorr]; 
for j=1:size(BEHAVIOR(1).d,1)
    binom(j,:)=1.96*(sqrt((y(j)*(1-y(j)))/BEHAVIOR(1).d(j).totchoice));
end
x=[BEHAVIOR(1).d(:).x]; 
x(x>=0)=x(x>=0)+1; % days after stage 2 are 1 indexed rather than 0 indexed
y=y*100;           % percent correct 
binom=binom*100;   % binomial confidence interval 
clearvars -except x y binom
% plot
figure; 
errorbar(x,y,binom, 'k', 'linewidth', 1.5, 'capsize', 0); hold on; 
plot(x,y, 'k.', 'markersize', 15); 
plot([-0.5 -0.5], [0 100], 'k--'); % stage 2 start 
plot([2.5 2.5], [0 100], 'k--');   % stage 3 start
hold off; 
xlabel('Days from start of stage 2'); 
ylabel('Performance (%)'); 
set(gca, 'fontsize', 12); 
set(gcf, 'color', 'w'); 
box off; 
ylim([20 100]);

%% figure 1d
clearvars
load('BEHAVIOR_learning.mat');
numanimals=size(BEHAVIOR,2); 
for i=1:numanimals
    mins(i,:)=BEHAVIOR(i).d(1).x;
    maxs(i,:)=BEHAVIOR(i).d(end).x;
end
PCORR=nan(numanimals,max(maxs));
days=min(mins):1:(max(maxs));
for i=1:numanimals
    ib=find(days==BEHAVIOR(i).d(1).x);
    ie=ib+numel(BEHAVIOR(i).d)-1;
    PCORR(i,ib:ie)=[BEHAVIOR(i).d(:).pcorr];
end
[~,ind]=sort([BEHAVIOR(:).s]); 
PCORR=PCORR(ind,:); 
clearvars -except PCORR days
% plot
figure; 
set(gcf, 'color','w'); 
imagesc(PCORR); 
set(gca, 'xtick', 3:5:numel(days),'xticklabel',days(3:5:end)+1); 
colormap(redblue);
caxis([.25 1]); 


%% figure 1e
clearvars 
load('ALL_VNS_BEHAVIOR.mat'); 
load('BEHAVIOR_learning.mat'); 
numani=size(vnsANALYSIS,2);
for j=1:numani
    for k=1:numani
        compind(j,k)=strcmp(vnsANALYSIS(j).NAME,BEHAVIOR(k).name);
    end
    days_s1(j,:)=BEHAVIOR(j).s1(2);
end
[si,~]=find(compind==1);
sex=[vnsANALYSIS(si).sex]';
genotype=[vnsANALYSIS(si).genotype]';
for j=1:numani
    if sex(j)==1&&genotype(j)==1
        group(j,:)=1;
    elseif sex(j)==1&&genotype(j)==2
        group(j,:)=2;
    elseif sex(j)==2&&genotype(j)==1
        group(j,:)=3;
    elseif sex(j)==2&&genotype(j)==2
        group(j,:)=4;
    end
end
clearvars -except days_s1 group sex genotype
% plot
markers={'.','o','+','v'};
figure; 
violin(days_s1, 'facecolor', [0.5 0.5 0.5],'mc', [], 'medc', []); hold on; 
for j=1:4
    clear ind
    ind=find(group==j);
    plotSpread(days_s1(ind),'distributionmarkers',markers{j});
    hold on;
    s1mean(j,:)=[mean(days_s1(ind)) std(days_s1(ind))];
    s1num(j,:)=numel(ind); 
end
errorbar(1.5, median(days_s1), iqr(days_s1),iqr(days_s1), 'color', 'k', 'marker', '+', 'capsize',0); 
hold off;
set(gca, 'ygrid', 'on'); 
set(gcf, 'color', 'w');
box off; 
ylabel('Days in stage 1') 
legend off;
% run stats
[~,~,stats]=anovan(days_s1,{sex, genotype});
[c,~,~,gnames] = multcompare(stats,'dimension',[1 2]);

%% figure 1f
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

all=nan(38,41); 
for i=1:38
    clear s3i pc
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
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
    end
end

y=smoothed(12,1:22);
x=1:1:22;
close all;
figure; plot(x,y,'k'); hold on; box off; set(gcf,'color','w');
for j=2:numel(x)-1
    clear fits temps
    fits=polyfit(x(j-1:j+1),y(j-1:j+1),1);
    temps=polyval(fits,[x(j-1)+0.65 x(j+1)-0.65]);
    plot([x(j-1)+0.65 x(j+1)-0.65],temps,'r--');
    vals(j-1,1:2)=temps;
end
ylabel('Performance(%)'); xlabel('Days in stage 3');

%% figure 1g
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
    clear pc s3i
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

for j=1:size(all_slope,2)
    n(j,:)=real(sqrt(38-(numel(find(isnan(all_slope(:,j))==1))+1)));
end
eb=real(nanstd(all_slope))'./n;

figure; 
plot((all_slope*100)', 'color', [0.8 0.8 0.8], 'linewidth',1); 
hold on;
errorbar(1:size(all_slope,2),nanmean(all_slope)*100, eb*100, 'k', 'linewidth', 2, 'capsize',0);
box off; 
set(gcf,'color','w');
ylabel('Slope (%/day)'); 
ylim([-10 10]); 
xlabel('Days')
xlim([0.5 11.5]);

%% figure 1h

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
x=-.1:0.005:.1;
h=histogram(all_slope,'binedges',x);
figure; 
plot(h.BinEdges(1:end-1)+0.0025,h.Values);
box off; 
set(gcf,'color','w');
xlabel('Slope'); 
ylabel('Counts'); 

%% figure 1i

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
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    perf_all(j,:)=[smoothed(j,1), smoothed(j,val_all(1)), smoothed(j,val_all(2))];
    [~,~,vals(k).stats]=anova1([vals(k).all(:,1) vals(j).all(:,val_all(1)) vals(j).all(:,val_all(2))],1:1:3,'off'); 
    vals(k).c=multcompare(vals(k).stats,'display','off');
end

figure; 
plot([1 2 3], perf_all, 'color',[0.8 0.8 0.8]); 
hold on; 
errorbar([1 2 3], mean([perf_all]), std(perf_all)./sqrt(38),'k.','markersize',20,'capsize',0); 
xlim([0.5 3.5]); box off; 
set(gcf,'color','w'); 
ylim([0.45 .9]);

[~,~,stats]=anova1(perf_all,1:1:3); 
c=multcompare(stats);

%% figure 1j
clearvars 
load('ALL_VNS_BEHAVIOR.mat'); 
load('BEHAVIOR_learning.mat'); 
numani=size(vnsANALYSIS,2);
for j=1:numani
    d1i=find([BEHAVIOR(j).d(:).numt]==9,1,'first'); 
    [~,i]=max([vnsANALYSIS(j).noVNSdata(:).pcorrall]); 
    d1pleft(j,:)=[1-BEHAVIOR(j).d(d1i).tcorr(1:4)' BEHAVIOR(j).d(d1i).tcorr(5) 1-BEHAVIOR(j).d(d1i).tcorr(6:end)'];
    maxpleft(j,:)=[1-vnsANALYSIS(j).noVNSdata(i).D.tcorr(1:4)' vnsANALYSIS(j).noVNSdata(i).D.tcorr(5) 1-vnsANALYSIS(j).noVNSdata(i).D.tcorr(6:end)']; 
end
d1pleft=d1pleft*100; 
maxpleft=maxpleft*100; 
x=[-1.5 -1 -.5 -.25 0 .25 .5 1 1.5];
G=[0 168 46]./255;
Q=[77 77 77]./255;
H=[128 128 128]./255;
O=[166 166 166]./255; 
OH=[194 194 194]./255;
colors=[OH;O;H;Q;G;Q;H;O;OH]; 
clearvars -except x maxpleft d1pleft colors 
% plot
figure; 
plot(x, maxpleft, 'color', [0.8 0.8 0.8],'linewidth',1); hold on; 
plot(x, d1pleft, '--','color', [0.8 0.8 0.8],'linewidth',1);
plot(x, mean(maxpleft), 'k', 'Linewidth', 3);
plot(x, mean(d1pleft), 'k--', 'Linewidth', 3);
for j=1:9
    plot(x(j), mean(maxpleft(:,j)), 'marker', 'o', 'markerfacecolor', colors(j,:),'markeredgecolor', 'k', 'linewidth', 1,'markersize', 15); 
    plot(x(j), mean(d1pleft(:,j)), 'marker', 'o', 'markerfacecolor', colors(j,:),'markeredgecolor', 'k', 'linewidth', 1,'markersize', 15); 
end
hold off; 
xlim([-1.75 1.75]); 
box off; 
set(gcf, 'color', 'w'); 
set(gca, 'fontsize', 12); 
ylabel('Reported center (%)'); 
xlabel('Distance from center (oct)'); 

%% fig 1k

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
    cn=pleft(1,5);
    all(i,1:size(pc,1))=pc;
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        cent(i,k)=pleft(k,5);
        combo=[combo; pc(k,:) pleft(k,5) nanmean(pleft(k,[4 6])) nanmean(pleft(k,[3 7])) nanmean(pleft(k,[2 8]))];
        quartoct(i,k)=nanmean(pleft(k,[4 6]));
        halfoct(i,k)=nanmean(pleft(k,[3 7]));
        oneoct(i,k)=nanmean(pleft(k,[2 8]));
    end
end

groups=1:1:40;
smoothed=nan(38,40); 
smoothedhalf=nan(38,40); 
smoothedquart=nan(38,40); 
smoothedoct=nan(38,40);
all_slope=nan(38,40); 
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
        smoothedhalf(k,j-1)=nanmean(halfoct(k,j-1:j+1));
        smoothedquart(k,j-1)=nanmean(quartoct(k,j-1:j+1));
        smoothedoct(k,j-1)=nanmean(oneoct(k,j-1:j+1));
    end
    for j=2:39
        clear allfit qfit hfit ofit
        vals(k).all(:,j-1)=smoothed(k,j-1:j+1); 
        allfit=polyfit(1:1:3,smoothed(k,j-1:j+1),1); 
        all_slope(k,j-1)=allfit(1); 
    end
end

[~,~,quartvals]=anova1(smoothedquart,groups,'off');
cq=multcompare(quartvals, 'Display','off'); 
[~,~,halfvals]=anova1(smoothedhalf,groups,'off');
ch=multcompare(halfvals, 'Display','off');
[~,~,octvals]=anova1(smoothedoct,groups,'off');
co=multcompare(octvals, 'Display','off');

days=nan(38,1);
for j=1:38
    val=[]; val1=[]; clear x;
    days(j,:)=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01,1,'first')+4;
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    stats(j).vals=[vals(j).all(:,val_all(1)) vals(j).all(:,val_all(2)) vals(j).all(:,val_all(end))];
    perf_quart(j,:)=[smoothedquart(j,1), smoothedquart(j,val_all(1)), smoothedquart(j,val_all(2))];
    perf_half(j,:)=[smoothedhalf(j,1), smoothedhalf(j,val_all(1)), smoothedhalf(j,val_all(2))];
    perf_oct(j,:)=[smoothedoct(j,1), smoothedoct(j,val_all(1)), smoothedoct(j,val_all(2))];
end

for j=1:size(smoothedquart,2)
    n(j,:)=real(sqrt(38-(numel(find(isnan(smoothedquart(:,j))==1))+1)));
end
ebq=real(nanstd(smoothedquart))'./n;
ebh=real(nanstd(smoothedhalf))'./n;
ebo=real(nanstd(smoothedoct))'./n;
figure; 
subplot(131); 
plot((smoothedquart*100)', 'color', [0.8 0.8 0.8], 'linewidth',1); 
hold on;
errorbar(1:size(smoothedquart,2),nanmean(smoothedquart)*100, ebq*100, 'k', 'linewidth', 2, 'capsize',0);
box off; 
ylabel('Report center (%)'); 
xlabel('Days');
ylim([0 100]);
xlim([0 11]); 
subplot(132); 
plot((smoothedhalf*100)', 'color', [0.8 0.8 0.8], 'linewidth',1); 
hold on;
errorbar(1:size(smoothedhalf,2),nanmean(smoothedhalf)*100, ebh*100, 'k', 'linewidth', 2, 'capsize',0);
box off; 
xlabel('Days');
ylim([0 100]);
xlim([0 11]); 
subplot(133); 
plot((smoothedoct*100)', 'color', [0.8 0.8 0.8], 'linewidth',1); 
hold on;
errorbar(1:size(smoothedoct,2),nanmean(smoothedoct)*100, ebo*100, 'k', 'linewidth', 2, 'capsize',0);
box off; 
xlabel('Days')
set(gcf,'color','w');
xlabel('Days');
ylim([0 100]);
xlim([0 11]); 

%% fig 1l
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
    cn=pleft(1,5);
    all(i,1:size(pc,1))=pc;
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        cent(i,k)=pleft(k,5);
        combo=[combo; pc(k,:) pleft(k,5) nanmean(pleft(k,[4 6])) nanmean(pleft(k,[3 7])) nanmean(pleft(k,[2 8]))];
        quartoct(i,k)=nanmean(pleft(k,[4 6]));
        halfoct(i,k)=nanmean(pleft(k,[3 7]));
        oneoct(i,k)=nanmean(pleft(k,[2 8]));
    end
end

smoothed=nan(38,40); 
smoothedhalf=nan(38,40); 
smoothedquart=nan(38,40); 
smoothedoct=nan(38,40);
all_slope=nan(38,40); 
for k=1:38
    for j=2:39
        smoothed(k,j-1)=nanmean(all(k,j-1:j+1));
        smoothedhalf(k,j-1)=nanmean(halfoct(k,j-1:j+1));
        smoothedquart(k,j-1)=nanmean(quartoct(k,j-1:j+1));
        smoothedoct(k,j-1)=nanmean(oneoct(k,j-1:j+1));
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
    val=[]; val1=[]; clear x;
    days(j,:)=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01,1,'first')+4;
    val_all=find(all_slope(j,4:end)<=0.01&all_slope(j,4:end)>-0.01)+4; 
    perf_quart(j,:)=[smoothedquart(j,1), smoothedquart(j,val_all(1)), smoothedquart(j,val_all(2))];
    perf_half(j,:)=[smoothedhalf(j,1), smoothedhalf(j,val_all(1)), smoothedhalf(j,val_all(2))];
    perf_oct(j,:)=[smoothedoct(j,1), smoothedoct(j,val_all(1)), smoothedoct(j,val_all(2))];
end

figure;
subplot(131);
plot(perf_quart','color',[0.8 0.8 0.8]);
hold on; errorbar(1:1:3,mean(perf_quart),std(perf_quart)./sqrt(38),'k.','markersize',20,'capsize',0);
xlim([0.5 3.5]); ylim([0 1])
box off; set(gcf,'color','w');
ylabel('Reported center(%)'); 
subplot(132);
plot(perf_half','color',[0.8 0.8 0.8]);
hold on; errorbar(1:1:3,mean(perf_half),std(perf_half)./sqrt(38),'k.','markersize',20,'capsize',0);
xlim([0.5 3.5]); ylim([0 1])
box off; set(gcf,'color','w');
subplot(133);
plot(perf_oct','color',[0.8 0.8 0.8]);
hold on; errorbar(1:1:3,mean(perf_oct),std(perf_oct)./sqrt(38),'k.','markersize',20,'capsize',0);
xlim([0.5 3.5]); ylim([0 1])
box off; set(gcf,'color','w');

[~,~,quartvals]=anova1(perf_quart,1:1:3,'off');
cq=multcompare(quartvals);
[~,~,halfvals]=anova1(perf_half,1:1:3,'off');
ch=multcompare(halfvals);
[~,~,octvals]=anova1(perf_oct,1:1:3,'off');
co=multcompare(octvals);

%% figure 2c

clearvars
load('ALL_VNS_BEHAVIOR.mat');
PCORR=nan(17,27);
for i=1:17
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
figure;
errorbar(1:1:25, nanmean(exp),nanstd(exp)./sqrt(7),'k', 'capsize',0); hold on;
errorbar(1:1:25, nanmean(sham),nanstd(sham)./sqrt(10),'k--', 'capsize',0);
plot([6.5 6.5], [-.2 .2],'k--');
plot([1 25], [0 0], 'k--'); 
set(gca,'fontsize',12,'xtick',7:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Change in performance (%)');
set(gcf,'color','w');
xlabel('Days of stimulation');
box off; 
%% figure 2d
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
shamind=1:1:10;
expind=11:1:17;
% plot
figure; 
plot([1 2],PCORR_preDur(expind,[1 2]),'color',[0.8 0.8 0.8], 'linewidth',1); hold on;
plot([0.75 2.25],nanmean(PCORR_preDur(expind,[1 2])),'k.','markersize',20);
plot([3 4],PCORR_preDur(shamind,[1 2]),'color',[0.8 0.8 0.8], 'linewidth',1); hold on;
plot([2.75 4.25],nanmean(PCORR_preDur(shamind,[1 2])),'ko','markersize',8);
box off; 
xlim([0.5 4.5]);
ylim([20 100]);
set(gcf,'color','w');
% stats
[~,expp]=ttest(PCORR_preDur(expind,1), PCORR_preDur(expind,2)); 
[~,shamp]=ttest(PCORR_preDur(shamind,1), PCORR_preDur(shamind,2)); 
%% figure 2e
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
% plot
figure; 
plotSpread({PCORR_preDur(expind,3),PCORR_preDur(shamind,3)}, 'distributionmarkers', {'.','o'});
box off; 
xlim([0.5 2.5]);
set(gcf,'color','w');
ylabel('Change in performance (%)'); 
ylim([-15 25]); 
% stats
[~,pvalue]=ttest2(PCORR_preDur(expind,3), PCORR_preDur(shamind,3)); 
%% figure 2f
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
exp=vnsANALYSIS(11:17); 
numexp=size(exp,2);
for i=1:numexp
    clear pl_pre pl_end
    pc_pre=nan(3,9); 
    pc_end=nan(3,9); 
    for k=0:2
        pc_pre(k+1,:)=[exp(i).noVNSdata(end-k).D.rawcorr]./[exp(i).noVNSdata(end-k).D.ttot];
    end
    for k=18:size(exp(i).VNSdata,2)
        pc_end(k-17,:)=[exp(i).VNSdata(k).D.rawcorr]./[exp(i).VNSdata(k).D.ttot]; 
    end
    pl_pre=[1-pc_pre(:,1:4) pc_pre(:,5) 1-pc_pre(:,6:end)]; 
    pl_end=[1-pc_end(:,1:4) pc_end(:,5) 1-pc_end(:,6:end)]; 
    
    ave_ppl(i,:)=nanmean(pl_pre); 
    ave_epl(i,:)=nanmean(pl_end); 
end
ave_ppl=ave_ppl*100; 
ave_epl=ave_epl*100;
% plot
figure; 
subplot(121); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_ppl', 'color', [0.8 0.8 0.8]); hold on; 
errorbar([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_ppl),std(ave_ppl)./sqrt(7), 'k', 'linewidth', 3, 'capsize',0); hold off; 
box off; 
ylim([0 100]);
xlim([-1.75 1.75]); 
subplot(122); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_epl', 'color', [171 187 232]./255); hold on; 
errorbar([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_epl),std(ave_epl)./sqrt(7), 'color',[68 104 204]./255, 'linewidth', 3, 'capsize',0);
box off; 
ylim([0 100]);
xlim([-1.75 1.75]);
set(gcf, 'color', 'w');
%% figure 2g
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
exp=vnsANALYSIS(11:17); 
numexp=size(exp,2);
for i=1:numexp
    clear pl_pre pl_end
    pc_pre=nan(3,1); 
    pc_end=nan(3,1); 
    for k=0:2
        pc_pre(k+1,:)=[exp(i).noVNSdata(end-k).D.rawcorr(5)]./[exp(i).noVNSdata(end-k).D.ttot(5)];
    end
    for k=18:size(exp(i).VNSdata,2)
        pc_end(k-17,:)=[exp(i).VNSdata(k).D.rawcorr(5)]./[exp(i).VNSdata(k).D.ttot(5)]; 
    end
    ave_ppl(i,:)=nanmean(pc_pre); 
    ave_epl(i,:)=nanmean(pc_end); 
end
ave_ppl=ave_ppl*100; 
ave_epl=ave_epl*100;

%sham
sham=vnsANALYSIS(1:10); 
numsham=size(sham,2);
for i=1:numsham
    clear pl_pre pl_end
    pc_pre=nan(3,1); 
    pc_end=nan(3,1); 
    for k=0:2
        pc_pre(k+1,:)=[sham(i).noVNSdata(end-k).D.rawcorr(5)]./[sham(i).noVNSdata(end-k).D.ttot(5)];
    end
    for k=18:size(sham(i).VNSdata,2)
        pc_end(k-17,:)=[sham(i).VNSdata(k).D.rawcorr(5)]./[sham(i).VNSdata(k).D.ttot(5)]; 
    end
    ave_ppls(i,:)=nanmean(pc_pre); 
    ave_epls(i,:)=nanmean(pc_end); 
end
ave_ppls=ave_ppls*100; 
ave_epls=ave_epls*100;

% plot
figure; 
plot([1 2],[ave_ppl ave_epl], 'color', [0.8 0.8 0.8]); hold on;
plot([1 2], mean([ave_ppl ave_epl]), '.','markersize',20);
plot([3 4],[ave_ppls ave_epls], '--','color', [0.8 0.8 0.8]);
plot([3 4], mean([ave_ppls ave_epls]), 'o','markersize',8); hold off; 

ylabel('Percent correct at 0 (%)'); 
ylim([0 100]); 
xlim([0.5 4.5]); 
box off; 
set(gcf, 'color', 'w'); 
% stats
[~,pvalue]=ttest(ave_ppl, ave_epl); 
[~,pvalue_s]=ttest(ave_ppls, ave_epls); 

%% figure 2h
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
exp=vnsANALYSIS(11:17); 
numexp=size(exp,2);
for i=1:numexp
    clear pl_pre pl_end
    pc_pre=nan(3,1); 
    pc_end=nan(3,1); 
    for k=0:2
        pc_pre(k+1,:)=[exp(i).noVNSdata(end-k).D.rawcorr(5)]./[exp(i).noVNSdata(end-k).D.ttot(5)];
    end
    for k=18:size(exp(i).VNSdata,2)
        pc_end(k-17,:)=[exp(i).VNSdata(k).D.rawcorr(5)]./[exp(i).VNSdata(k).D.ttot(5)]; 
    end
    ave_ppl(i,:)=nanmean(pc_pre); 
    ave_epl(i,:)=nanmean(pc_end); 
end
ave_ppl=ave_ppl*100; 
ave_epl=ave_epl*100;

%sham
sham=vnsANALYSIS(1:10); 
numsham=size(sham,2);
for i=1:numsham
    clear pl_pre pl_end
    pc_pre=nan(3,1); 
    pc_end=nan(3,1); 
    for k=0:2
        pc_pre(k+1,:)=[sham(i).noVNSdata(end-k).D.rawcorr(5)]./[sham(i).noVNSdata(end-k).D.ttot(5)];
    end
    for k=18:size(sham(i).VNSdata,2)
        pc_end(k-17,:)=[sham(i).VNSdata(k).D.rawcorr(5)]./[sham(i).VNSdata(k).D.ttot(5)]; 
    end
    ave_ppls(i,:)=nanmean(pc_pre); 
    ave_epls(i,:)=nanmean(pc_end); 
end
ave_ppls=ave_ppls*100; 
ave_epls=ave_epls*100;

% plot
figure;
plotSpread({[ave_epl-ave_ppl],[ave_epls-ave_ppls]},'distributionmarkers', {'.','o'});
xlim([0.5 2.5])
set(gcf,'color','w')
box off;
% stats
[~,pval]=ttest2([ave_epl-ave_ppl],[ave_epls-ave_ppls], 'tail', 'right');

%% figure 2i
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
quartoct=nan(17,23); 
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
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
shamind=1:1:10; 
expind=11:1:17; 
quartoct=quartoct*100; 
halfoct=halfoct*100;
clearvars -except quartoct halfoct shamind expind
% plot
x=-2:1:20;
figure;
subplot(121); % normalized response correct at quarter octave
errorbar(x,nanmean(quartoct(expind,:)),nanstd(quartoct(expind,:))./sqrt(numel(expind)),'k', 'capsize', 0, 'linewidth',1); hold on;
errorbar(x,nanmean(quartoct(shamind,:)),nanstd(quartoct(shamind,:))./sqrt(numel(shamind)),'k--', 'capsize', 0, 'linewidth',1);
box off;
set(gcf, 'color', 'w')
set(gca, 'fontsize',12,'xtick',[-2,1,7,13,19],'xticklabel',[-2,1,7,13,19]);
ylim([30 110]);
xlim([-3.5 20.5]); 
ylabel('Norm. reported center (%)'); 
subplot(122); % normalized response correct at half octave
errorbar(x,nanmean(halfoct(expind,:)),nanstd(halfoct(expind,:))./sqrt(numel(expind)),'b', 'capsize', 0, 'linewidth',1);hold on;
errorbar(x,nanmean(halfoct(shamind,:)),nanstd(halfoct(shamind,:))./sqrt(numel(shamind)),'b--', 'capsize', 0, 'linewidth',1);
box off;
set(gcf, 'color', 'w')
set(gca, 'fontsize',12,'xtick',[-2,1,7,13,19],'xticklabel',[-2,1,7,13,19]);
ylim([30 110]);
xlim([-2.5 20.5]); 
xlabel('Days of stimulation'); 
%% figure 2j
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
quartoct=nan(17,23); 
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
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
    end
end
shamind=1:1:10; 
expind=11:1:17; 
quartoct=quartoct*100; 
quartoct_ave=[nanmean(quartoct(:,1:3),2) nanmean(quartoct(:,end-2:end),2)];
clearvars -except quartoct_ave shamind expind
% plot
figure; 
plot([1 2], quartoct_ave(expind,:), 'color', [0.8 0.8 0.8]); hold on; 
plot([0.75 2.25], mean(quartoct_ave(expind,:)),'.', 'markersize',20); 
plot([3 4], quartoct_ave(shamind,:), '--','color', [0.8 0.8 0.8]);
plot([2.75 4.25], mean(quartoct_ave(shamind,:)), 'o','markersize',8);
box off; 
set(gcf,'color','w'); 
ylim([20 120]);
xlim([0.5 4.5]);
%stats
[~,p_exp]=ttest(quartoct_ave(expind,1),quartoct_ave(expind,2));
[~,p_sham]=ttest(quartoct_ave(shamind,1),quartoct_ave(shamind,2));
%% figure 2k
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
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
shamind=1:1:10; 
expind=11:1:17; 
halfoct=halfoct*100; 
halfoct_ave=[nanmean(halfoct(:,1:3),2) nanmean(halfoct(:,end-2:end),2)];
clearvars -except halfoct_ave shamind expind
% plot
figure; 
plot([1 2], halfoct_ave(expind,:), 'color', [0.8 0.8 0.8]); hold on; 
plot([0.75 2.25], mean(halfoct_ave(expind,:)),'.', 'markersize',20); 
plot([3 4], halfoct_ave(shamind,:), '--','color', [0.8 0.8 0.8]);
plot([2.75 4.25], mean(halfoct_ave(shamind,:)), 'o','markersize',8);
box off; 
set(gcf,'color','w'); 
ylim([20 120]); 
xlim([0.5 4.5]);
%stats
[~,p_exp]=ttest(halfoct_ave(expind,1),halfoct_ave(expind,2));
[~,p_sham]=ttest(halfoct_ave(shamind,1),halfoct_ave(shamind,2));
%% figure 2l
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
quartoct=nan(17,23); 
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
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
shamind=1:1:10; 
expind=11:1:17; 
halfoct=halfoct*100; 
quartoct=quartoct*100; 
halfoct_ave=[nanmean(halfoct(:,1:3),2) nanmean(halfoct(:,end-2:end),2)];
halfoct_ave(:,3)=halfoct_ave(:,2)-halfoct_ave(:,1); 
quartoct_ave=[nanmean(quartoct(:,1:3),2) nanmean(quartoct(:,end-2:end),2)];
quartoct_ave(:,3)=quartoct_ave(:,2)-quartoct_ave(:,1); 
clearvars -except quartoct_ave halfoct_ave shamind expind
% plot
figure;
plotSpread({quartoct_ave(expind,3),quartoct_ave(shamind,3),halfoct_ave(expind,3),halfoct_ave(shamind,3)},'distributionmarkers', {'.','o','.','o'});
xlim([0.5 4.5])
set(gcf,'color','w')
box off;
%stats
[~,pval_quart]=ttest2(quartoct_ave(expind,3), quartoct_ave(shamind,3),'tail','left');
[~,pval_half]=ttest2(halfoct_ave(expind,3), halfoct_ave(shamind,3),'tail','left');
%% figure 3a
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for j=1:17
    clear pc
    for i=0:2
        for k=1:4
            clear corr  vals
            x1=vnsANALYSIS(j).VNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j).VNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
            corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
            pc(i+1,k)=corr./(x2-x1+1);%choice; 
        end
    end
    acutepc(j,:)=nanmean(pc); 
end
shamind=1:1:10; 
expind=11:1:17; 
acutepc=acutepc*100;
clearvars -except acutepc shamind expind
B=[68 104 204]./255;
%plot
figure;
subplot(121);
plot([1 2 3 4], acutepc(expind,:), 'color', [0.8 0.8 0.8], 'linewidth',1); hold on;
errorbar(1, mean(acutepc(expind,1)), std(acutepc(expind,1))./sqrt(numel(expind)),'k.', 'markersize', 20, 'capsize', 0); 
errorbar(2, mean(acutepc(expind,2)), std(acutepc(expind,2))./sqrt(numel(expind)),'.', 'color', B, 'markersize', 20, 'capsize', 0);
errorbar(3, mean(acutepc(expind,3)), std(acutepc(expind,3))./sqrt(numel(expind)),'k.', 'markersize', 20, 'capsize',0)
errorbar(4, mean(acutepc(expind,4)), std(acutepc(expind,4))./sqrt(numel(expind)),'.', 'color', B, 'markersize', 20, 'capsize', 0);
box off; 
xlim([0.5 4.5]); ylim([20 100]);
ylabel('Performance (%)');
set(gca, 'fontsize', 12);
xlabel('Blocks');
subplot(122);
plot([1 2 3 4], acutepc(shamind,:),'--', 'color', [0.8 0.8 0.8], 'linewidth',1); hold on;
errorbar(1, mean(acutepc(shamind,1)), std(acutepc(shamind,1))./sqrt(numel(shamind)),'ko', 'markersize', 8, 'capsize', 0); 
errorbar(2, mean(acutepc(shamind,2)), std(acutepc(shamind,2))./sqrt(numel(shamind)),'o', 'color', B, 'markersize', 8, 'capsize', 0);
errorbar(3, mean(acutepc(shamind,3)), std(acutepc(shamind,3))./sqrt(numel(shamind)),'ko', 'markersize', 8, 'capsize', 0); 
errorbar(4, mean(acutepc(shamind,4)), std(acutepc(shamind,4))./sqrt(numel(shamind)),'o', 'color', B,'markersize', 8, 'capsize', 0); 
xlim([0.5 4.5]); ylim([20 100]);
box off; 
set(gca, 'fontsize', 12);
set(gcf, 'color', 'w');

% stats
groups={'1', '2', '3', '4'};
[~,~,stats]=anova1(acutepc(expind,:), groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 

groups={'1', '2', '3', '4'};
[~,~,statss]=anova1(acutepc(shamind,:), groups);
[c,~,~,gnames] = multcompare(statss);
statss=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 
%% figure 3b
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for j=1:17
    clear pc 
    for i=0:2
        for k=1:4
            clear corr vals
            x1=vnsANALYSIS(j).VNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j).VNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
            corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
            pc(i+1,k)=corr./(x2-x1+1);
        end
    end
    acutepc(j,:)=nanmean(pc); 
end
shamind=1:1:10; 
expind=11:1:17; 
acutepc=acutepc*100;
pcorr_acrossblocks=[mean(acutepc(:,[1 3]),2) mean(acutepc(:,[2 4]),2)];
pcorr_acrossblocks(:,3)=pcorr_acrossblocks(:,2)-pcorr_acrossblocks(:,1); 
% plot
figure;
plotSpread({pcorr_acrossblocks(expind,3), pcorr_acrossblocks(shamind,3)}); hold on; 
errorbar(0.75,mean(pcorr_acrossblocks(expind,3)),std(pcorr_acrossblocks(expind,3))./sqrt(numel(expind)),'k.');
errorbar(2.25,mean(pcorr_acrossblocks(shamind,3)),std(pcorr_acrossblocks(shamind,3))./sqrt(numel(shamind)),'k.');
box off; 
set(gcf, 'color','w');   
ylabel('Change in perfomance (%)'); 
set(gca, 'fontsize',12);  
%stats
[~,pval]=ttest2(pcorr_acrossblocks(expind,3), pcorr_acrossblocks(shamind,3));
%% figure 3c
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for j=11:17
    clear pc rr
    for i=0:2
        for k=1:4
            clear corr choice vals
            x1=vnsANALYSIS(j).noVNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j).noVNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j).noVNSdata(end-i).A(x1:x2,:);
            corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
            pc(i+1,k)=corr./(x2-x1+1);
        end
    end
    acutepc(j-10,:)=nanmean(pc); 
end
acutepc=acutepc*100; 
clearvars -except acutepc
% plot
figure;
plot([1 2 3 4], acutepc, 'color', [0.8 0.8 0.8], 'linewidth',1); hold on;
errorbar([1 2 3 4], mean(acutepc), std(acutepc)./sqrt(7),'k.', 'markersize', 20, 'capsize', 0); 
box off; 
xlim([0.5 4.5]); ylim([20 100]);
ylabel('Performance (%)');
set(gca, 'fontsize', 12);
set(gcf, 'color', 'w'); 
xlabel('Blocks');
% stats
groups={'1', '2', '3', '4'};
[~,~,stats]=anova1(acutepc, groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 
%% figure 3d
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for j=1:17
    clear sepbytones
    for i=0:2
        for k=1:4
            clear vals
            x1=vnsANALYSIS(j).VNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j).VNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
            tones=unique(vals(:,5)); 
            for t=1:numel(tones)
                clear tind
                tind=find(vals(:,5)==tones(t));
                sepbytones(i+1).tcorr(t,k)=numel(find(vals(tind,7)==1|vals(tind,7)==2))./numel(tind);
            end
        end
    end
    clear tpc_noVNS tpc_VNS
    for i=1:3
        tpc_noVNS(i,:)=mean(sepbytones(i).tcorr(:,[1 3]),2);
        tpc_VNS(i,:)=mean(sepbytones(i).tcorr(:,[2 4]),2);        
    end
    tcorr_nv(j,:)=nanmean(tpc_noVNS);
    tcorr_v(j,:)=nanmean(tpc_VNS);
end
tprc_nv=[1-tcorr_nv(:,1:4) tcorr_nv(:,5) 1-tcorr_nv(:,6:end)];
tprc_v=[1-tcorr_v(:,1:4) tcorr_v(:,5) 1-tcorr_v(:,6:end)];
tprc_nv=tprc_nv*100; 
tprc_v=tprc_v*100; 
clearvars -except tprc_nv tprc_v
% plot
x=[-1.5 -1 -.5 -.25 0 .25 .5 1 1.5];
shamind=1:1:10;
expind=11:1:17;
B=[68 104 204]./255;
LB=tint(B,.7);
figure;
subplot(121); 
plot(x,tprc_nv(expind,:),'color',[0.8 0.8 0.8],'linewidth',1); hold on; 
plot(x,tprc_v(expind,:),'color',LB,'linewidth',1); 
plot(x,mean(tprc_nv(expind,:)),'k','linewidth',2); 
plot(x,mean(tprc_v(expind,:)),'color',B,'linewidth',2); 
box off; 
xlim([-1.75 1.75]); ylim([0 100])
ylabel('Percent reported center (%)');
xlabel('Distance from center (oct)'); 
subplot(122); 
plot(x,tprc_nv(shamind,:),'--','color',[0.8 0.8 0.8],'linewidth',1); hold on; 
plot(x,tprc_v(shamind,:),'--','color',LB,'linewidth',1); 
plot(x,mean(tprc_nv(shamind,:)),'k--','linewidth',2); 
plot(x,mean(tprc_v(shamind,:)),'--','color',B,'linewidth',2); 
box off; 
xlim([-1.75 1.75]); ylim([0 100])
ylabel('Percent reported center (%)'); 
set(gcf,'color', 'w'); 
%% figure 3e
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for j=1:17
    clear sepbytones
    for i=0:2
        for k=1:4
            clear vals
            x1=vnsANALYSIS(j).VNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j).VNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
            tones=unique(vals(:,5)); 
            for t=1:numel(tones)
                clear tind
                tind=find(vals(:,5)==tones(t));
                sepbytones(i+1).tcorr(t,k)=numel(find(vals(tind,7)==1|vals(tind,7)==2))./numel(tind);
            end
        end
    end
    clear tpc_noVNS tpc_VNS
    for i=1:3
        tpc_noVNS(i,:)=mean(sepbytones(i).tcorr(:,[1 3]),2);
        tpc_VNS(i,:)=mean(sepbytones(i).tcorr(:,[2 4]),2);        
    end
    tcorr_nv(j,:)=nanmean(tpc_noVNS);
    tcorr_v(j,:)=nanmean(tpc_VNS);
end
diff_tpc=tcorr_v-tcorr_nv;
meandiff_tpc=[mean(diff_tpc(:,[1 9]),2) mean(diff_tpc(:,[2 8]),2) mean(diff_tpc(:,[3 7]),2) mean(diff_tpc(:,[4 6]),2) diff_tpc(:,5)];
meandiff_tpc=meandiff_tpc*100; 
x=[-1.5 -1 -.5 -.25 0];
shamind=1:1:10;
expind=11:1:17;
figure; 
plot(x,meandiff_tpc(expind,:),'color',[0.8 0.8 0.8],'linewidth',1); hold on; 
plot(x,mean(meandiff_tpc(expind,:)),'k','linewidth',2); 
plot(x,meandiff_tpc(shamind,:),'--','color',[0.8 0.8 0.8],'linewidth',1);  
plot(x,mean(meandiff_tpc(shamind,:)),'k--','linewidth',2); 
box off; 
xlim([-1.75 0.25]); ylim([-100 100])
ylabel('Percent reported center (%)');
xlabel('Distance from center (oct)'); 
set(gcf,'color','w'); 
set(gca,'xtick',x,'xticklabel',{'+/-1.5', '1','.5','.25','0'}); 
% stats
g(shamind,:)=1;
g(expind,:)=2;
group=[];
groupg=[];
res=[];
for j=1:5
    group=[group;g];
    groupg=[groupg;ones(17,1)*j];
    res=[res;meandiff_tpc(:,j)];
end
[~,~,stats]=anovan(res,{group, groupg});
[c,~,~,gnames] = multcompare(stats,'dimension',[1 2]);
%% figure 3f
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for j=1:17
    % percent correct acute (during stimulation)
    clear rr
    for i=0:2
        for k=1:4
            clear choice vals
            x1=vnsANALYSIS(j).VNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j).VNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
            choice=numel(find(vals(:,7)==1|vals(:,7)==2|vals(:,7)==3|vals(:,7)==4));
            rr(i+1,k)=choice./(x2-x1+1); 
        end
    end
    acuterr(j,:)=nanmean(rr); 
end
acuterr=acuterr*100; 
shamind=1:1:10; 
expind=11:1:17;
clearvars -except acuterr shamind expind
% plot
figure;
subplot(121); 
plot([1 2 3 4], acuterr(expind,:), 'color', [0.8 0.8 0.8], 'linewidth',1); hold on;
errorbar([1 2 3 4], mean(acuterr(expind,:)), std(acuterr(expind,:))./sqrt(7),'k.', 'markersize', 20, 'capsize', 0); 
box off; 
xlim([0.5 4.5]); ylim([20 100]);
ylabel('Performance (%)');
set(gca, 'fontsize', 12);
set(gcf, 'color', 'w'); 
xlabel('Blocks');
subplot(122); 
plot([1 2 3 4], acuterr(shamind,:), 'color', [0.8 0.8 0.8], 'linewidth',1); hold on;
errorbar([1 2 3 4], mean(acuterr(shamind,:)), std(acuterr(shamind,:))./sqrt(10),'ko', 'markersize', 8, 'capsize', 0); 
box off; 
xlim([0.5 4.5]); ylim([20 100]);
ylabel('Performance (%)');
set(gca, 'fontsize', 12);
set(gcf, 'color', 'w'); 
xlabel('Blocks');

% stats
groups={'1', '2', '3', '4'};
[~,~,stats]=anova1(acuterr(expind,:), groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 
groups={'1', '2', '3', '4'};
[~,~,statss]=anova1(acuterr(shamind,:), groups);
[c,~,~,gnames] = multcompare(statss);
statss=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 

%% figure 3g
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for j=1:17
    clear rr
    for i=0:2
        for k=1:4
            clear choice vals
            x1=vnsANALYSIS(j).VNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j).VNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
            choice=numel(find(vals(:,7)==1|vals(:,7)==2|vals(:,7)==3|vals(:,7)==4));
            rr(i+1,k)=choice./(x2-x1+1); 
        end
    end
    acuterr(j,:)=nanmean(rr); 
end
acuterr=acuterr*100; 
shamind=1:1:10; 
expind=11:1:17;
averr_acrossblocks=[mean(acuterr(:,[1 3]),2) mean(acuterr(:,[2 4]),2)]; 
averr_acrossblocks(:,3)=averr_acrossblocks(:,2)-averr_acrossblocks(:,1); 
clearvars -except averr_acrossblocks shamind expind
% plot
figure;
plotSpread({averr_acrossblocks(expind,3), averr_acrossblocks(shamind,3)}); hold on; 
errorbar([0.75 2.25], [mean(averr_acrossblocks(expind,3)) mean(averr_acrossblocks(shamind,3))],[std(averr_acrossblocks(expind,3))./sqrt(7) std(averr_acrossblocks(shamind,3))./sqrt(10)],'k.','markersize',20,'capsize',0); 
box off; 
set(gcf, 'color', 'w'); 
[~,p]=ttest2(averr_acrossblocks(expind,3), averr_acrossblocks(shamind,3)); 
%% figure 3h
clearvars
load('ALL_VNS_BEHAVIOR.mat');
PCORR=nan(2,25);
for i=1:7    
    x=5:-1:(4-size(vnsANALYSIS(12).noVNSdata,2)+1);
    for k=0:size(vnsANALYSIS(12).noVNSdata,2)-1
        clear x1 x2 corr vals
        x1=vnsANALYSIS(12).noVNSdata(end-k).IND(1,1);
        x2=vnsANALYSIS(12).noVNSdata(end-k).IND(1,2);
        vals=vnsANALYSIS(12).noVNSdata(end-k).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2));  
        PCORR(1,x(k+1))=corr./(x2-x1+1);
        clear x1 x2 corr vals
        x1=vnsANALYSIS(12).noVNSdata(end-k).IND(2,1);
        x2=vnsANALYSIS(12).noVNSdata(end-k).IND(5,2);
        vals=vnsANALYSIS(12).noVNSdata(end-k).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2));  
        PCORR(2,x(k+1))=corr./(x2-x1+1);
    end
    for k=1:size(vnsANALYSIS(12).VNSdata,2)    
        clear x1 x2 corr vals
        x1=vnsANALYSIS(12).VNSdata(k).IND(1,1);
        x2=vnsANALYSIS(12).VNSdata(k).IND(1,2);
        vals=vnsANALYSIS(12).VNSdata(k).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        PCORR(1,k+5)=corr./(x2-x1+1);   
        clear x1 x2 corr vals
        x1=vnsANALYSIS(12).VNSdata(k).IND(2,1);
        x2=vnsANALYSIS(12).VNSdata(k).IND(5,2);
        vals=vnsANALYSIS(12).VNSdata(k).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        PCORR(2,k+5)=corr./(x2-x1+1);   
    end
end
for j=1:4
    smoothedPCORR(:,j)=nanmean(PCORR(:,j:j+1),2);
end
for j=6:24
    smoothedPCORR(:,j-1)=nanmean(PCORR(:,j:j+1),2);
end
normsmoothedPCORR=(smoothedPCORR-nanmean(smoothedPCORR(:,1:4),2));
%plot
figure;
plot(normsmoothedPCORR'*100);
box off; 
ylabel('Animal #');
set(gcf,'color','w');
xlabel('Days of stimulation');
ylim([-15 25]); 
%% figure 3i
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
figure;
errorbar(1:1:25, nanmean(exp),nanstd(exp)./sqrt(7),'k', 'capsize',0); hold on;
errorbar(1:1:25, nanmean(sham),nanstd(sham)./sqrt(10),'k--', 'capsize',0);
plot([6.5 6.5], [-.2 .2],'k--');
plot([1 25], [0 0], 'k--'); 
set(gca,'fontsize',12,'xtick',7:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Change in performance (%)');
set(gcf,'color','w');
xlabel('Days of stimulation');
box off; 
%% figure 3j
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for j=1:17
    clear pre_pc
    for i=0:2
        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).noVNSdata(end-i).IND(1,1);
        x2=vnsANALYSIS(j).noVNSdata(end-i).IND(1,2);
        vals=vnsANALYSIS(j).noVNSdata(end-i).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        pre_pc(i+1,:)=corr./(x2-x1+1); 

        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).VNSdata(end-i).IND(1,1);
        x2=vnsANALYSIS(j).VNSdata(end-i).IND(1,2);
        vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        dur_pc(i+1,:)=corr./(x2-x1+1);   
    end
    pre_acutepc(j,:)=nanmean(pre_pc); 
    dur_acutepc(j,:)=nanmean(dur_pc); 
end
pre_acutepc=pre_acutepc*100;
dur_acutepc=dur_acutepc*100;
shamind=1:1:10;
expind=11:1:17;
% plot
figure; 
plot([1 2], [pre_acutepc(expind,:) dur_acutepc(expind,:)], 'color',[0.8 0.8 0.8]); hold on; 
plot([0.75 2.25], mean([pre_acutepc(expind,:) dur_acutepc(expind,:)]), '.', 'markersize', 20);
plot([3 4], [pre_acutepc(shamind,:) dur_acutepc(shamind,:)], '--','color',[0.8 0.8 0.8]); hold on; 
plot([2.75 4.25], mean([pre_acutepc(shamind,:) dur_acutepc(shamind,:)]), 'o', 'markersize', 8);
box off; 
set(gcf,'color','w'); 
ylim([20 100]); xlim([0.5 4.5]); 
ylabel('Performance in block 1 (%)'); 
xlabel('Days'); 
set(gca,'xtick',[1:1:4], 'xticklabel', {'-2-0', '18-20', '-2-0', '18-20'},'fontsize',12); 
%stats
[~,pval_exp]=ttest(pre_acutepc(expind,:),dur_acutepc(expind,:));
[~,pval_sham]=ttest(pre_acutepc(shamind,:),dur_acutepc(shamind,:));
%% figure 3k
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for j=1:17
    clear pre_pc
    for i=0:2
        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).noVNSdata(end-i).IND(1,1);
        x2=vnsANALYSIS(j).noVNSdata(end-i).IND(1,2);
        vals=vnsANALYSIS(j).noVNSdata(end-i).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        pre_pc(i+1,:)=corr./(x2-x1+1); 
        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).VNSdata(end-i).IND(1,1);
        x2=vnsANALYSIS(j).VNSdata(end-i).IND(1,2);
        vals=vnsANALYSIS(j).VNSdata(end-i).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        dur_pc(i+1,:)=corr./(x2-x1+1);   
    end
    pre_acutepc(j,:)=nanmean(pre_pc); 
    dur_acutepc(j,:)=nanmean(dur_pc); 
end
pre_acutepc=pre_acutepc*100;
dur_acutepc=dur_acutepc*100;
shamind=1:1:10;
expind=11:1:17;
diff_acutepc=dur_acutepc-pre_acutepc; 
% plot
figure;
plotSpread({diff_acutepc(expind), diff_acutepc(shamind)}); hold on; 
errorbar([0.75 2.25], [mean(diff_acutepc(expind)), mean(diff_acutepc(shamind))], [std(diff_acutepc(expind))./sqrt(7), std(diff_acutepc(shamind))./sqrt(10)],'k.','markersize',20,'capsize',0); 
box off; 
set(gcf,'color','w'); 
ylim([-12 25]); 
ylabel('Change in block 1 performance(%)'); 
set(gca,'fontsize',12); 
%stats
[h,p]=ttest2(diff_acutepc(expind), diff_acutepc(shamind),'tail','right');
%% figure 3l
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
ii=18:1:20;
for j=1:17
    clear pre_pc dur_pc
    ii=18:1:size(vnsANALYSIS(j).VNSdata,2); 
    for i=0:2
        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).noVNSdata(end-i).IND(1,1);
        x2=vnsANALYSIS(j).noVNSdata(end-i).IND(1,2);
        vals=vnsANALYSIS(j).noVNSdata(end-i).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        pre_pc(i+1,1)=corr./(x2-x1+1); 
        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).noVNSdata(end-i).IND(2,1);
        x2=vnsANALYSIS(j).noVNSdata(end-i).IND(5,2);
        vals=vnsANALYSIS(j).noVNSdata(end-i).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        pre_pc(i+1,2)=corr./(x2-x1+1); 
    end
    for i=1:numel(ii)
        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).VNSdata(ii(i)).IND(1,1);
        x2=vnsANALYSIS(j).VNSdata(ii(i)).IND(1,2);
        vals=vnsANALYSIS(j).VNSdata(ii(i)).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        dur_pc(i,1)=corr./(x2-x1+1);
        clear x1 x2 corr vals
        x1=vnsANALYSIS(j).VNSdata(ii(i)).IND(2,1);
        x2=vnsANALYSIS(j).VNSdata(ii(i)).IND(5,2);
        vals=vnsANALYSIS(j).VNSdata(ii(i)).A(x1:x2,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        dur_pc(i,2)=corr./(x2-x1+1);
    end
    pre_acutepc(j,:)=nanmean(pre_pc); 
    dur_acutepc(j,:)=nanmean(dur_pc); 
end
pre_acutepc=pre_acutepc*100;
dur_acutepc=dur_acutepc*100;
diff_b1(:,1)=dur_acutepc(:,1)-pre_acutepc(:,1);
diff_b2(:,1)=dur_acutepc(:,2)-pre_acutepc(:,2);  
shamind=1:1:10;
expind=11:1:17;
% plot
figure; 
plot(diff_b1(expind,1), diff_b2(expind,1),'k.','markersize',20); hold on; 
plot(diff_b1(shamind,1), diff_b2(shamind,1),'ko','markersize',8); 
box off; 
set(gcf,'color','w'); 
ylim([-25 30]); 
xlim([-25 30]); 
% stats
[R_exp,p_exp]=corrcoef(diff_b1(expind,1),diff_b2(expind,1));
[R_sham,p_sham]=corrcoef(diff_b1(shamind,1),diff_b2(shamind,1));
%% figure 4b
clearvars
load('EXAMPLE_REGION_IMAGING.mat'); 
for k=1:2
    clear tuningcurve fftrials Fall bfreq inds_ex cellValid cellIDMap...
          pcellIDMap validCellList pvalidCellList
    [freq,cell]=find(example_region(k).tuningcurve.h==1);
    todel=[];
    for s=1:numel(freq)
        td=find(example_region(k).tuningcurve.med(freq(s),cell(s))<=8);
        if isempty(td)==0
            todel=[todel;s];
        end
    end
    freq(todel)=[];
    cell(todel)=[];
    [cell,~,dup]=unique(cell);
    for i=1:numel(cell)
        if numel(find(dup==i))>1
            possfreq=freq(dup==i);
            [~,mi]=max(example_region(k).tuningcurve.med(possfreq,cell(i)));
            bfreq(i,:)=possfreq(mi);
        else
            bfreq(i,:)=freq(dup==i);
        end
    end
    clear cellValid cellIDMap pcellIDMap validCellList pvalidCellList
    cellValid=example_region(k).Fall.iscell(:,1);
    cellIDMap=zeros(size(example_region(k).Fall.ops.meanImg));
    pcellIDMap=zeros(size(example_region(k).Fall.ops.meanImg));
    validCellList=find(cellValid(:,1)==1);
    validCellList(example_region(k).inds_ex)=[];
    pvalidCellList=validCellList(cell);
    for iCell=1:length(validCellList)
        cellID=validCellList(iCell);
        roiPix=sub2ind(size(cellIDMap),example_region(k).Fall.stat{cellID}.ypix+1,example_region(k).Fall.stat{cellID}.xpix+1);
        cellIDMap(roiPix)=iCell;
    end
    for iCell=1:length(pvalidCellList)
        clear pc
        cellID=pvalidCellList(iCell);
        roiPix=sub2ind(size(pcellIDMap),example_region(k).Fall.stat{cellID}.ypix+1,example_region(k).Fall.stat{cellID}.xpix+1);
        pcellIDMap(roiPix)=bfreq(iCell,:);
    end
    figure(10);
    subplot(1,2,k); 
    imagesc(pcellIDMap); hold on;
    colormap([0 0 0; redblue(size(example_region(k).tuningcurve.med,1))]);
    B=bwboundaries(cellIDMap);
    visboundaries(B,'color', 'k','linewidth',0.5);
    caxis([-0.5 size(example_region(k).tuningcurve.med,1)+.5]);
    box off; 
    axis square;
    colorbar;
    set(gcf,'color','w'); 
    figure(11);
    subplot(1,2,k); 
    imagesc(example_region(k).Fall.ops.meanImg);  hold on;
    B=bwboundaries(cellIDMap);
    visboundaries(B,'color', 'k','linewidth',0.5);
    colormap('gray');
    caxis([min(min(example_region(k).Fall.ops.meanImg)).*2 max(max(example_region(k).Fall.ops.meanImg))./3]);
    box off; 
    axis square;
    colorbar;
    set(gcf,'color','w'); 
end
%% figure 4d
clearvars;
load('ALL_IMAGING_SUMMARY.mat'); 
figure; 
plot(exp.pr(:,[1 2])', 'color', [0.8 0.8 0.8]); 
hold on; 
plot(mean(exp.pr(:,[1 2])),'b.', 'markersize',20); 
plot(sham.pr(:,[1 2])', '--','color', [0.8 0.8 0.8]); 
hold on; 
plot(mean(sham.pr(:,[1 2])),'ko', 'markersize',8); 
xlim([0.5 2.5]); ylim([0 .5]); 
box off; 
set(gca, 'fontsize',12); 
set(gcf, 'color','w');
% stats
[h,p_exp]=ttest(exp.pr(:,1),exp.pr(:,2));
[h,p_sham]=ttest(sham.pr(:,1),sham.pr(:,2));
[h,p]=ttest2(exp.pr(:,2)-exp.pr(:,1),sham.pr(:,2)-sham.pr(:,1));
%% figure 4e
clearvars;
load('EXAMPLE_CELL_IMAGING.mat');
ti=[1 4 7 9 11];
figure;
for j=1:5
    subplot(3,5,j);
    plot(exampleneuron.init.fftrials(ti(j),128).df,'color',[0.8 0.8 0.8]);
    hold on;
    plot(mean(exampleneuron.init.fftrials(ti(j),128).df,2),'k','linewidth',2);
    ylim([-50 600]);
    box off;
    subplot(3,5,j+5);
    plot(exampleneuron.fivedays.fftrials(ti(j),24).df,'color',[0.8 0.8 0.8]);
    hold on;
    plot(mean(exampleneuron.fivedays.fftrials(ti(j),24).df,2),'k','linewidth',2);
    ylim([-50 600]);
    box off;
    subplot(3,5,j+10);
    plot(exampleneuron.twelvedays.fftrials(ti(j),50).df,'color',[0.8 0.8 0.8]);
    hold on;
    plot(mean(exampleneuron.twelvedays.fftrials(ti(j),50).df,2),'k','linewidth',2);
    ylim([-50 600]);
    box off;
end
set(gcf,'color','w');
%% figure 4f
clearvars
load('EXAMPLE_CELL_IMAGING.mat'); 
% plot
figure; plot(exampleneuron.init.tuningcurve.mean(:,128));
hold on;  
plot(exampleneuron.fifteenmin.tuningcurve.mean(:,128));
plot(exampleneuron.fivedays.tuningcurve.mean(:,24));
plot(exampleneuron.twelvedays.tuningcurve.mean(:,50));
set(gcf,'color','w')
box off;
%% figure 4g
clearvars;
load('EXAMPLE_ANIMAL_IMAGING.mat'); 
%plot
presp=presp*100; 
figure; 
for j=1:4
    plot(presp(j,:)-((j-1)*10)); hold on; 
    plot([0.5 9.5], -[(j-1)*10 (j-1)*10],'k--'); 
end
box off; 
set(gcf,'color','w'); 
ylim([-33 40]); 
set(gca,'xtick',1:1:9, 'xticklabel', {'4',' ','8',' ','16',' ','32', ' ', '64'}); 
xlabel('Frequency (kHz)'); 
%% figure 4h
clearvars;
load('ALL_IMAGING_SUMMARY.mat'); 
figure; 
plot([1 2 3],exp.min15pc', 'color', [0.8 0.8 0.8]); hold on; 
plot([1 2 3],mean(exp.min15pc),'b.', 'markersize',20); 
xlim([0.5 3.5]); ylim([-2 8]); 
box off; 
set(gca, 'fontsize',12); 
set(gcf,'color','w'); 
% stats
groups={'1', '2', '3'};
[~,~,stats]=anova1(exp.min15pc, groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 
%% figure 4i
clearvars;
load('ALL_IMAGING_SUMMARY.mat'); 
figure; 
plot([1 2 3],exp.hrs2pc','color', [0.8 0.8 0.8]); 
hold on; 
plot([1 2 3],mean(exp.hrs2pc),'b.', 'markersize',20); 
xlim([0.5 3.5]); ylim([-2 8]); 
box off; 
set(gca, 'fontsize',12); 
set(gcf, 'color','w');
% stats
groups={'1', '2', '3'};
[~,~,stats]=anova1(exp.hrs2pc, groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 

%% figure 4j
clearvars;
load('ALL_IMAGING_SUMMARY.mat'); 
figure;
plot([1 2 3], exp.d5pc', 'color', [0.8 0.8 0.8]); 
hold on; 
plot([1 2 3], mean(exp.d5pc),'b.', 'markersize',20); 
plot([4 5 6], sham.d5pc', '--','color', [0.8 0.8 0.8]); 
hold on; 
plot([4 5 6], mean(sham.d5pc),'k.', 'markersize',20); 
xlim([0.5 6.5]); ylim([-2 8]); 
box off; 
set(gca, 'fontsize',12); 
set(gcf, 'color','w');
% stats
groups={'1', '2', '3'};
[~,~,stats]=anova1(exp.d5pc, groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 
groups={'1', '2', '3'};
[~,~,sstats]=anova1(sham.d5pc, groups);
[c,~,~,gnames] = multcompare(sstats);
sstats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 
%% figure 4k
clearvars;
load('ALL_IMAGING_SUMMARY.mat'); 
figure;
plotSpread(exp.daystomax(:,1)); hold on; 
errorbar(1.25, mean(exp.daystomax(:,1)),std(exp.daystomax(:,1)),'k.', 'markersize',20, 'capsize',0);
box off; 
set(gcf,'color', 'w'); 
%% figure 4l
clearvars;
load('ALL_IMAGING_SUMMARY.mat'); 
figure;
plot([1 2 3], exp.mpc', 'color', [0.8 0.8 0.8]); 
hold on; 
plot([1 2 3], mean(exp.mpc),'b.', 'markersize',20); 
plot([4 5 6], sham.mpc', '--','color', [0.8 0.8 0.8]); 
hold on; 
plot([4 5 6], mean(sham.mpc),'k.', 'markersize',20); 
xlim([0.5 6.5]); ylim([-2 8]); 
box off; 
set(gca, 'fontsize',12); 
set(gcf, 'color','w');
% stats
groups={'1', '2', '3'};
[~,~,stats]=anova1(exp.mpc, groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 
groups={'1', '2', '3'};
[~,~,sstats]=anova1(sham.mpc, groups);
[c,~,~,gnames] = multcompare(sstats);
sstats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))];
%% figure 5b
clearvars;
load('ALL_PHOTOMETRY.mat'); 
sr=round(data_vns(1).samprate);
vals=mean(data_vns(1).df(:,(floor(sr*0.5):floor(sr*3))),2);
[~,mi]=sort(vals,'descend');
pi=size(data_vns(1).pre,2);
for j=1:20
    clear F0 F df
    F0=mean(data_vns(1).pre(j,end-floor(sr/2):end));
    F=[data_vns(1).pre(j,end-floor(sr/2):end) data_vns(1).dur(j,:)];
    df=(F-F0)./F0;
    sv(j,:)=[smooth(df(1:floor(sr/2)),200)', smooth(df(floor(sr/2):end),200)'];
end
%plot
figure;
imagesc(sv(mi,:));
caxis([-.1 .1]);
colormap(redblue);
hold on; plot([500 500], [0.5 20.5],'k--')
xti=[-500:500:floor(size(sv,2)./sr)*1000];
set(gca,'xtick',xti,'xticklabel',-1:.5:numel(xti));
box off;
set(gcf,'color','w');
set(gca,'fontsize',12);
xlabel('Time(s)')
ylabel('Trial #');
%% figure 5c
clearvars;
load('ALL_PHOTOMETRY.mat'); 
pi=size(data_vns(1).pre,2);
sv=[];
pre=[];
for i=1:size(data_vns,2)
    sr=round(data_vns(i).samprate);
    for j=1:20
        clear F0 F df
        F0=mean(data_vns(i).pre(j,end-floor(sr/2):end));
        F=[data_vns(i).pre(j,end-sr:end) data_vns(i).dur(j,:)];
        df=(F-F0)./F0;
        sv=[sv;smooth(df,200)'];%smooth(df(1:sr),200)', smooth(df(sr+1:end),200)'];
        pre=[pre;mean(df(floor(sr/2):sr))];
    end
end
li=find(pre<=0);
x=-sr:1:size(sv,2)-sr-1;
% plot
figure; 
shadedErrorBar(x/sr,mean(sv(li,:))*100,(std(sv(li,:))*100)./sqrt(numel(li))); hold on;
plot([0 0.5],[2 2],'b'); 
box off; 
xlim([-.7 4.5]);
set(gcf,'color','w'); 
xlabel('Time (s)'); 
%% figure 5f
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
F0=mean(extracted(14).vals(4).F(1:80));
exdF=(extracted(14).vals(4).F-F0)./F0;
% plot
figure; 
plot(smooth(exdF,10).*100, 'color', [0.8 0.8 0.8]);hold on;
x=100:100:1220;
for j=1:numel(x)
    plot([x(j) x(j)], [-10 15],'k');
end
ylim([-10 20]);
xlim([380 1220]);
box off; 
set(gcf, 'color', 'w'); 
%% figure 5g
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
for j=1:12
    smoothed(j,:)=[smooth(extracted(14).vals(4).df(j,:))'];
end
%plot
figure; plot(smoothed', 'color', [0.8 0.8 0.8])
hold on; plot(mean(smoothed), 'k','linewidth',2)
box off; set(gcf, 'color','w') 
xlim([2 20]);

 %% figure 5h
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
regionmeans=[];
for j=1:size(extracted,2)
    f_i=arrayfun(@(x)contains(x.name,extracted(j).name),f);
    ii=find(f_i==1);
    regionmeans=[regionmeans; extracted(j).aves.pmean extracted(j).aves.mean,...
                 ones(numel(extracted(j).aves.mean),1)*j,...
                 ones(numel(extracted(j).aves.mean),1)*ii];
end
aninum=unique(regionmeans(:,4));
fr=[4,4,30,30,30,4,4];
fr(2)=[];
for j=1:numel(aninum)
    clear ind region regiondf
    ind=find(regionmeans(:,4)==aninum(j));
    aves(j,:)=mean(regionmeans(ind,1:2));
    regionnum(j,:)=numel(ind);
    region=unique(regionmeans(ind,3)); 
    for i=1:numel(region)
        combo=[];
        for m=1:size(extracted(region(i)).vals,2)
            combo=[combo;mean(extracted(region(i)).vals(m).df)];
        end
        regiondf(i,:)=mean(combo,1); 
    end
    
    animal(j).df=mean(regiondf,1);
    animal(j).time=0:(1/fr(j)):(size(animal(j).df,2)/fr(j));
    animal(j).time=animal(j).time(2:end);
end
%plot
figure;
smoothval=[4 15 15 15 4 4];
for j=1:6
    plot(animal(j).time, smooth(animal(j).df,smoothval(j)),'k');
    hold on;
end
xlim([0.5 4]);
box off;
%% figure 5i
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
regionmeans=[];
for j=1:size(extracted,2)
    f_i=arrayfun(@(x)contains(x.name,extracted(j).name),f);
    ii=find(f_i==1);
    regionmeans=[regionmeans; extracted(j).aves.pmean extracted(j).aves.mean,...
                 ones(numel(extracted(j).aves.mean),1)*j,...
                 ones(numel(extracted(j).aves.mean),1)*ii];
end
aninum=unique(regionmeans(:,4));
fr=[4,4,30,30,30,4,4];
fr(2)=[];
for j=1:numel(aninum)
    clear ind region regiondf
    ind=find(regionmeans(:,4)==aninum(j));
    aves(j,:)=mean(regionmeans(ind,1:2));
end
%plot
figure; 
plot(aves','color',[0.8 0.8 0.8]);
hold on; 
errorbar([0.85 2.15],mean(aves), std(aves)./sqrt(numel(aninum)),...
         'k.','capsize',0,'markersize',20);
box off; 
set(gcf, 'color','w'); 
set(gca,'fontsize',12);
ylabel('Mean dF/F'); 
xlim([.5 2.5]);
%stats
[~,p]=ttest(aves(:,1), aves(:,2));
%% figure 5k
clearvars
load('ALL_VNS_ATROPINE_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for i=1:numani
    sal_tcorr(i,:)=BEHAVIOR(i).saline.D.rawcorr./BEHAVIOR(i).saline.D.ttot;
    atro_tcorr(i,:)=BEHAVIOR(i).atro.D.rawcorr./BEHAVIOR(i).atro.D.ttot;
end
sal_pleft=[1-sal_tcorr(:,1:4) sal_tcorr(:,5) 1-sal_tcorr(:,6:end)]*100; 
atro_pleft=[1-atro_tcorr(:,1:4) atro_tcorr(:,5) 1-atro_tcorr(:,6:end)]*100; 
clearvars -except sal_pleft atro_pleft
% plot
figure;  
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],sal_pleft, 'color', [0.8 0.8 0.8]); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(sal_pleft), 'k', 'linewidth', 3);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],atro_pleft, 'color', [255 186 106]./255);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(atro_pleft),'color', [255 136 0]./255, 'linewidth', 3);
box off; 
ylim([0 100]);
xlim([-1.75 1.75]); 
set(gcf, 'color', 'w');
%% figure 5l
clearvars
load('ALL_VNS_ATROPINE_BEHAVIOR.mat');  
numani=size(BEHAVIOR,2);
for i=1:numani
    clear tcorr pleft
    tcorr=[[BEHAVIOR(i).saline.D.rawcorr./BEHAVIOR(i).saline.D.ttot]';[BEHAVIOR(i).atro.D.rawcorr./BEHAVIOR(i).atro.D.ttot]'];
    pleft=[1-tcorr(:,1:4) tcorr(:,5) 1-tcorr(:,6:end)];
    cn=pleft(1,5);
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
halfoct=halfoct*100; 
quartoct=quartoct*100; 
clearvars -except quartoct halfoct 
% plot
figure;
plot([1 2], quartoct, 'color', [0.8 0.8 0.8]); hold on; 
errorbar([0.75 2.25], mean(quartoct), std(quartoct)./sqrt(5),'k.','markersize',20); 
plot([3 4], halfoct, 'color', [0.8 0.8 0.8]); hold on; 
errorbar([2.75 4.25], mean(halfoct), std(halfoct)./sqrt(5),'k.','markersize',20); 
xlim([0.5 4.5]); ylim([20 140]); 
set(gcf,'color','w')
box off;
ylabel('Norm. reported center'); 
%stats
[~,pval_quart]=ttest(quartoct(:,1), quartoct(:,2),'tail','left');
[~,pval_half]=ttest(halfoct(:,1), halfoct(:,2),'tail','left');
%% figure 6b
clearvars
load('ALL_VNS_BEHAVIOR.mat');
PCORR=nan(15,26);
for i=1:15
    x=6:-1:(5-size(vnsANALYSIS(i+17).noVNSdata,2)+1);
    for k=0:size(vnsANALYSIS(i+17).noVNSdata,2)-1
        PCORR(i,x(k+1))=vnsANALYSIS(i+17).noVNSdata(end-k).pcorrall;
    end
    for k=1:size(vnsANALYSIS(i+17).VNSdata,2)
        PCORR(i,k+6)=vnsANALYSIS(i+17).VNSdata(k).pcorrall;
    end
end
for j=1:5
    smoothedPCORR(:,j)=nanmean(PCORR(:,j:j+1),2);
end
for j=7:25
    smoothedPCORR(:,j-1)=nanmean(PCORR(:,j:j+1),2);
end
normsmoothedPCORR=(smoothedPCORR-nanmean(smoothedPCORR(:,1:5),2));


exp=normsmoothedPCORR(1:8,:); 
sham=normsmoothedPCORR(9:end,:); 
figure;
errorbar(1:1:24, nanmean(exp),nanstd(exp)./sqrt(8),'k', 'capsize',0); hold on;
errorbar(1:1:24, nanmean(sham),nanstd(sham)./sqrt(7),'k--', 'capsize',0);
plot([5.5 5.5], [-.1 .1],'k--');
plot([1 24], [0 0], 'k--'); 
set(gca,'fontsize',12,'xtick',6:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Change in performance (%)');
set(gcf,'color','w');
xlabel('Days of stimulation');
box off; 

%% figure 6c
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:15
    clear pre dur
    for k=0:2
        pre(k+1)=vnsANALYSIS(i+17).noVNSdata(end-k).D.totcorr./vnsANALYSIS(i+17).noVNSdata(end-k).D.totchoice;
        dur(k+1)=vnsANALYSIS(i+17).VNSdata(end-k).D.totcorr./vnsANALYSIS(i+17).VNSdata(end-k).D.totchoice;
    end
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
    [~,pvalue(i)]=ttest(pre',dur');
end
PCORR_preDur=PCORR_preDur*100; 
shamind=9:1:15;
expind=1:1:8;
% plot
figure; 
plot([1 2],PCORR_preDur(expind,[1 2]),'color',[0.8 0.8 0.8], 'linewidth',1); hold on;
plot([0.75 2.25],nanmean(PCORR_preDur(expind,[1 2])),'k.','markersize',20);
plot([3 4],PCORR_preDur(shamind,[1 2]),'color',[0.8 0.8 0.8], 'linewidth',1); hold on;
plot([2.75 4.25],nanmean(PCORR_preDur(shamind,[1 2])),'ko','markersize',8);
box off; 
xlim([0.5 4.5]);
ylim([20 100]);
set(gcf,'color','w');
% stats
[~,expp]=ttest(PCORR_preDur(expind,1), PCORR_preDur(expind,2)); 
[~,shamp]=ttest(PCORR_preDur(shamind,1), PCORR_preDur(shamind,2)); 
%% figure 6d
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:15
    clear pre dur
    for k=0:2
        pre(k+1)=vnsANALYSIS(i+17).noVNSdata(end-k).D.totcorr./vnsANALYSIS(i+17).noVNSdata(end-k).D.totchoice;
        dur(k+1)=vnsANALYSIS(i+17).VNSdata(end-k).D.totcorr./vnsANALYSIS(i+17).VNSdata(end-k).D.totchoice;
    end
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
    [~,pvalue(i)]=ttest(pre',dur');
end
PCORR_preDur=PCORR_preDur*100;
PCORR_preDur(:,3)=PCORR_preDur(:,2)-PCORR_preDur(:,1);
shamind=9:1:15;
expind=1:1:8;
% plot
figure; 
plotSpread({PCORR_preDur(expind,3),PCORR_preDur(shamind,3)}, 'distributionmarkers', {'.','o'});
box off; 
xlim([0.5 2.5]);
set(gcf,'color','w');
ylabel('Change in performance (%)'); 
ylim([-15 25]); 
% stats
[~,pvalue]=ttest2(PCORR_preDur(expind,3), PCORR_preDur(shamind,3), 'tail', 'right'); 
%% figure 6e
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:15
    clear pl_pre pl_end pc_pre pc_end
    for k=0:2
        pc_pre(k+1,:)=[vnsANALYSIS(i+17).noVNSdata(end-k).D.tcorr];
        pc_end(k+1,:)=[vnsANALYSIS(i+17).VNSdata(end-k).D.tcorr]; 
    end
    pl_pre=[1-pc_pre(:,1:4) pc_pre(:,5) 1-pc_pre(:,6:end)]; 
    pl_end=[1-pc_end(:,1:4) pc_end(:,5) 1-pc_end(:,6:end)]; 
    
    ave_ppl(i,:)=nanmean(pl_pre); 
    ave_epl(i,:)=nanmean(pl_end); 
end
ave_ppl=ave_ppl*100; 
ave_epl=ave_epl*100;
shamind=9:1:15;
expind=1:1:8;
% plot
figure; 
subplot(121); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_ppl(expind,:)', 'color', [0.8 0.8 0.8]); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_ppl(expind,:)),'k', 'linewidth', 3);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_epl(expind,:)', 'color', [171 187 232]./255); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_epl(expind,:)),'color',[68 104 204]./255, 'linewidth', 3); hold off; 
box off; 
ylim([0 100]);
xlim([-1.75 1.75]); 
subplot(122); 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_ppl(shamind,:)', '--','color', [0.8 0.8 0.8]); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_ppl(shamind,:)),'k--', 'linewidth', 3);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_epl(shamind,:)', '--','color', [171 187 232]./255); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_epl(shamind,:)),'--','color',[68 104 204]./255, 'linewidth', 3); hold off; 
box off; 
ylim([0 100]);
xlim([-1.75 1.75]); 
set(gcf, 'color', 'w');
%% figure 6f
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for i=1:15
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(k+1,:)=[vnsANALYSIS(i+17).noVNSdata(end-k).D.tcorr];
        pc(k+4,:)=[vnsANALYSIS(i+17).VNSdata(end-k).D.tcorr];
    end
    pleft=[1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
    end
end
shamind=9:1:15;
expind=1:1:8;
quartoct=quartoct*100; 
quartoct_ave=[nanmean(quartoct(:,1:3),2) nanmean(quartoct(:,end-2:end),2)];
clearvars -except quartoct_ave shamind expind
% plot
figure;
plot([1 2], quartoct_ave(expind,:), 'color', [0.8 0.8 0.8]); hold on; 
plot([.75 2.25], mean(quartoct_ave(expind,:)), '.', 'markersize',20); 
plot([3 4], quartoct_ave(shamind,:), 'color', [0.8 0.8 0.8]); 
plot([2.75 4.25], mean(quartoct_ave(shamind,:)), '.', 'markersize',20); hold off;
xlim([0.5 4.5])
set(gcf,'color','w')
box off;
%stats
[~,pval_exp]=ttest(quartoct_ave(expind,1), quartoct_ave(expind,2));
[~,pval_sham]=ttest(quartoct_ave(shamind,1), quartoct_ave(shamind,2));
%% figure 6g
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for i=1:15
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(k+1,:)=[vnsANALYSIS(i+17).noVNSdata(end-k).D.tcorr];
        pc(k+4,:)=[vnsANALYSIS(i+17).VNSdata(end-k).D.tcorr];
    end
    pleft=[1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
shamind=9:1:15;
expind=1:1:8;
halfoct=halfoct*100; 
halfoct_ave=[nanmean(halfoct(:,1:3),2) nanmean(halfoct(:,end-2:end),2)];
clearvars -except halfoct_ave shamind expind
% plot
figure;
plot([1 2], halfoct_ave(expind,:), 'color', [0.8 0.8 0.8]); hold on; 
plot([.75 2.25], mean(halfoct_ave(expind,:)), '.', 'markersize',20); 
plot([3 4], halfoct_ave(shamind,:), 'color', [0.8 0.8 0.8]); hold on; 
plot([2.75 4.25], mean(halfoct_ave(shamind,:)), '.', 'markersize',20); 
xlim([0.5 4.5])
set(gcf,'color','w')
box off;
%stats
[~,pval_exp]=ttest(halfoct_ave(expind,1), halfoct_ave(expind,2));
[~,pval_sham]=ttest(halfoct_ave(shamind,1), halfoct_ave(shamind,2));
%% figure 6h
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for i=1:15
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(k+1,:)=[vnsANALYSIS(i+17).noVNSdata(end-k).D.tcorr];
        pc(k+4,:)=[vnsANALYSIS(i+17).VNSdata(end-k).D.tcorr];
    end
    pleft=[1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        oct(i,k)=nanmean(pleftnorm(k,[2 8]));
    end
end
shamind=9:1:15;
expind=1:1:8;
oct=oct*100; 
oct_ave=[nanmean(oct(:,1:3),2) nanmean(oct(:,end-2:end),2)];
clearvars -except oct_ave shamind expind
% plot
figure;
plot([1 2], oct_ave(expind,:), 'color', [0.8 0.8 0.8]); hold on; 
plot([.75 2.25], mean(oct_ave(expind,:)), '.', 'markersize',20); 
plot([3 4], oct_ave(shamind,:), 'color', [0.8 0.8 0.8]); 
plot([2.75 4.25], mean(oct_ave(shamind,:)), '.', 'markersize',20); 
xlim([0.5 4.5])
set(gcf,'color','w')
box off;
%stats
[~,pval_exp]=ttest(oct_ave(expind,1),oct_ave(expind,2));
[~,pval_sham]=ttest(oct_ave(shamind,1),oct_ave(shamind,2));
%% figure 6i 
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for i=1:15
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(k+1,:)=[vnsANALYSIS(i+17).noVNSdata(end-k).D.tcorr];
        pc(k+4,:)=[vnsANALYSIS(i+17).VNSdata(end-k).D.tcorr];
    end
    pleft=[1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
        oct(i,k)=nanmean(pleftnorm(k,[2 8]));
    end
end
shamind=9:1:15;
expind=1:1:8;
halfoct=halfoct*100; 
quartoct=quartoct*100; 
oct=oct*100; 
halfoct_ave=[nanmean(halfoct(:,1:3),2) nanmean(halfoct(:,end-2:end),2)];
halfoct_ave(:,3)=halfoct_ave(:,2)-halfoct_ave(:,1); 
quartoct_ave=[nanmean(quartoct(:,1:3),2) nanmean(quartoct(:,end-2:end),2)];
quartoct_ave(:,3)=quartoct_ave(:,2)-quartoct_ave(:,1); 
oct_ave=[nanmean(oct(:,1:3),2) nanmean(oct(:,end-2:end),2)];
oct_ave(:,3)=oct_ave(:,2)-oct_ave(:,1); 
clearvars -except quartoct_ave halfoct_ave oct_ave shamind expind
% plot
figure;
plotSpread({halfoct_ave(expind,3),halfoct_ave(shamind,3),oct_ave(expind,3),oct_ave(shamind,3)},'distributionmarkers', {'.','o','.','o'});
xlim([0.5 4.5])
set(gcf,'color','w')
box off;
%stats
[~,pval_quart]=ttest2(quartoct_ave(expind,3), quartoct_ave(shamind,3),'tail','left');
[~,pval_half]=ttest2(halfoct_ave(expind,3), halfoct_ave(shamind,3),'tail','left');
[~,pval_oct]=ttest2(oct_ave(expind,3), oct_ave(shamind,3),'tail','left');
%% figure 6j
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for j=1:8
    clear pc
    for i=0:2
        pc(i+1,:)=vnsANALYSIS(j+17).VNSdata(end-i).acutepcorrall(1:4); 
    end
    acutepc(j,:)=nanmean(pc); 
end
acutepc=acutepc*100;
clearvars -except acutepc
%plot
figure;
plot([1 2 3 4], acutepc, 'color', [0.8 0.8 0.8], 'linewidth',1); hold on;
errorbar([1 2 3 4], mean(acutepc), std(acutepc)./sqrt(8),'k.', 'markersize', 20, 'capsize', 0); 
box off; 
xlim([0.5 4.5]); ylim([50 100]);
ylabel('Performance (%)');
set(gca, 'fontsize', 12);
xlabel('Blocks');
set(gcf,'color','w'); 
% stats
groups={'1', '2', '3', '4'};
[~,~,stats]=anova1(acutepc, groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 

%% figure 6k
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for j=1:8
    clear pc
    for i=0:2
        for k=1:4
            clear corr choice vals
            x1=vnsANALYSIS(j+17).VNSdata(end-i).IND(k,1);
            x2=vnsANALYSIS(j+17).VNSdata(end-i).IND(k,2);
            vals=vnsANALYSIS(j+17).VNSdata(end-i).A(x1:x2,:);
            choice=numel(find(vals(:,7)==1|vals(:,7)==2|vals(:,7)==3|vals(:,7)==4)); 
            rr(i+1,k)=choice./(x2-x1+1);%choice; 
        end
    end
    acuterr(j,:)=nanmean(rr); 
end
acuterr=acuterr*100;
clearvars -except acuterr
%plot
figure;
plot([1 2 3 4], acuterr, 'color', [0.8 0.8 0.8], 'linewidth',1); hold on;
errorbar([1 2 3 4], mean(acuterr), std(acuterr)./sqrt(8),'k.', 'markersize', 20, 'capsize', 0); 
box off; 
xlim([0.5 4.5]); ylim([40 100]);
ylabel('Performance (%)');
set(gca, 'fontsize', 12);
xlabel('Blocks');
set(gcf,'color','w');
% stats
groups={'1', '2', '3', '4'};
[~,~,stats]=anova1(acuterr, groups);
[c,~,~,gnames] = multcompare(stats);
stats=[gnames(c(:,1)), gnames(c(:,2)), num2cell(c(:,3:6))]; 

%% figure 6l
clearvars
load('ALL_VNS_BEHAVIOR.mat');
for j=1:15
    clear b1pc b1dc
    for i=0:2
        b1pc(i+1,:)=vnsANALYSIS(j+17).noVNSdata(end-i).acutepcorrall(1);
        b1dc(i+1,:)=vnsANALYSIS(j+17).VNSdata(end-i).acutepcorrall(1);
    end
    block1(j,:)=[nanmean(b1pc) nanmean(b1dc)];
    [~,pval.b1pc(j,:)]=ttest(b1pc,b1dc);
end
% plot
figure; 
plot([1 2], block1(1:8,:), 'color',[0.8 0.8 0.8]); hold on;
errorbar([0.75 2.25], nanmean(block1(1:8,:)), nanstd(block1(1:8,:))./sqrt(8),'k.','markersize',20,'capsize',0);
plot([3 4], block1(9:end,:), 'color',[0.8 0.8 0.8]); hold on;
errorbar([2.75 4.25], nanmean(block1(9:end,:)), nanstd(block1(9:end,:))./sqrt(7),'k.','markersize',20,'capsize',0);

box off; 
set(gcf, 'color','w');
set(gca, 'fontsize',12);
% stats
[~,p]=ttest(block1(1:8,1), block1(1:8,2)); 
[~,ps]=ttest(block1(9:end,1), block1(9:end,2));
%% figure 6m
clearvars
load('ALL_VNS_BEHAVIOR.mat');
for j=1:15
    clear b1pc b1dc b2dc b2pc
    for i=0:2
        b1pc(i+1,:)=vnsANALYSIS(j+17).noVNSdata(end-i).acutepcorrall(1);
        b1dc(i+1,:)=vnsANALYSIS(j+17).VNSdata(end-i).acutepcorrall(1);
        clear x1 vals corr choice
        x1=vnsANALYSIS(j+17).noVNSdata(end-i).IND(2,1);
        vals=vnsANALYSIS(j+17).noVNSdata(end-i).A(x1:end,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        choice=numel(find(vals(:,7)==1|vals(:,7)==2|vals(:,7)==3|vals(:,7)==4)); 
        b2pc(i+1,:)=corr./choice;
        clear x1 vals corr choice
        x1=vnsANALYSIS(j+17).VNSdata(end-i).IND(2,1);
        vals=vnsANALYSIS(j+17).VNSdata(end-i).A(x1:end,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        choice=numel(find(vals(:,7)==1|vals(:,7)==2|vals(:,7)==3|vals(:,7)==4)); 
        b2dc(i+1,:)=corr./choice; 
    end
    block1(j,:)=[nanmean(b1pc) nanmean(b1dc)];
    block2(j,:)=[nanmean(b2pc) nanmean(b2dc)];
    [~,pval.b1pc(j,:)]=ttest(b1pc,b1dc);
end
block1(:,3)=block1(:,2)-block1(:,1);
block2(:,3)=block2(:,2)-block2(:,1);
[R,p]=corrcoef(block1(1:8,3),block2(1:8,3));
[Rs,ps]=corrcoef(block1(9:end,3),block2(9:end,3));
pfit=polyfit(block1(1:8,3),block2(1:8,3),1);
x=[-.15 .25];
y=polyval(pfit,x);
%plot
figure; 
plot(block1(1:8,3), block2(1:8,3),'k.','markersize',20); hold on; 
plot(block1(9:end,3), block2(9:end,3),'ko','markersize',8); hold on; 
% plot(x,y,'r--'); 
box off; 
set(gcf, 'color','w');
ylim([-.15 .25]); xlim([-.15 .25]); 
%% figure 7b
clearvars
load('ALL_VNS_BEHAVIOR.mat');
PCORR=nan(13,25);
ind=[11 12 13 14 15 16 17 33 34 35 36 37 38];
for i=1:13
    x=5:-1:(4-size(vnsANALYSIS(ind(i)).noVNSdata,2)+1);
    for k=0:size(vnsANALYSIS(ind(i)).noVNSdata,2)-1
        PCORR(i,x(k+1))=vnsANALYSIS(ind(i)).noVNSdata(end-k).pcorrall;
    end
    for k=1:size(vnsANALYSIS(ind(i)).VNSdata,2)
        PCORR(i,k+5)=vnsANALYSIS(ind(i)).VNSdata(k).pcorrall;
    end
end
for j=1:4
    smoothedPCORR(:,j)=nanmean(PCORR(:,j:j+1),2);
end
for j=6:24
    smoothedPCORR(:,j-1)=nanmean(PCORR(:,j:j+1),2);
end
normsmoothedPCORR=(smoothedPCORR-nanmean(smoothedPCORR(:,1:4),2));

exp=normsmoothedPCORR(1:7,:); 
bfinh=normsmoothedPCORR(8:end,:); 

figure;
errorbar(1:1:23, nanmean(exp),nanstd(exp)./sqrt(7),'k', 'capsize',0); hold on;
errorbar(1:1:23, nanmean(bfinh),nanstd(bfinh)./sqrt(6),'k--', 'capsize',0);
plot([4.5 4.5], [-.2 .2],'k--');
plot([1 24], [0 0], 'k--'); 
set(gca,'fontsize',12,'xtick',7:3:size(normsmoothedPCORR,2),'xticklabel',1:3:20);
ylabel('Change in performance (%)');
set(gcf,'color','w');
xlabel('Days of stimulation');
box off;
%% figure 7c
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:6
    for k=0:2
        pre(k+1)=vnsANALYSIS(i+32).noVNSdata(end-k).pcorrall; 
        dur(k+1)=vnsANALYSIS(i+32).VNSdata(end-k).pcorrall;
    end
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
    [~,pvalue(i)]=ttest(pre',dur');
end
PCORR_preDur=PCORR_preDur*100;
clearvars -except PCORR_preDur
% plot
figure; 
plot([1 2],PCORR_preDur(:,[1 2]),'color',[0.8 0.8 0.8], 'linewidth',1); hold on;
plot([0.75 2.25],nanmean(PCORR_preDur(:,[1 2])),'k.','markersize',20);
box off; 
xlim([0.5 2.5]);
ylim([20 100]);
set(gcf,'color','w');
% stats
[~,p]=ttest(PCORR_preDur(:,1), PCORR_preDur(:,2)); 

%% figure 7d
clearvars
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:6
    for k=0:2
        pre(k+1)=vnsANALYSIS(i+32).noVNSdata(end-k).pcorrall;
        dur(k+1)=vnsANALYSIS(i+32).VNSdata(end-k).pcorrall;
    end
    PCORR_preDur(i,:)=[nanmean(pre) nanmean(dur)];
end
PCORR_preDur=PCORR_preDur*100;
PCORR_preDur(:,3)=PCORR_preDur(:,2)-PCORR_preDur(:,1); 

for i=11:17
    pre=nan(3,1);
    dur=nan(3,1);
    for k=0:2
        pre(k+1)=vnsANALYSIS(i).noVNSdata(end-k).D.totcorr./size(vnsANALYSIS(i).noVNSdata(end-k).D.data,1);
    end
    for k=18:size(vnsANALYSIS(i).VNSdata,2)
        dur(k-17)=vnsANALYSIS(i).VNSdata(k).D.totcorr./size(vnsANALYSIS(i).VNSdata(k).D.data,1);
    end
    exp_PCORR_preDur(i-10,:)=[nanmean(pre) nanmean(dur)];
end
exp_PCORR_preDur=exp_PCORR_preDur*100; 
exp_PCORR_preDur(:,3)=exp_PCORR_preDur(:,2)-exp_PCORR_preDur(:,1); 
%plot
figure; 
plotSpread({exp_PCORR_preDur(:,3),PCORR_preDur(:,3)});
box off; 
set(gcf, 'color', 'w');
ylim([-15 25]); 
%stats
[~,p]=ttest2(exp_PCORR_preDur(:,3),PCORR_preDur(:,3));
%% figure 7e
load('ALL_VNS_BEHAVIOR.mat'); 
for i=1:6
    clear pl_pre pl_end pc_pre pc_end
    for k=0:2
        pc_pre(k+1,:)=[vnsANALYSIS(i+32).noVNSdata(end-k).D.tcorr]; 
        pc_end(k+1,:)=[vnsANALYSIS(i+32).VNSdata(end-k).D.tcorr];
    end
    pl_pre=[1-pc_pre(:,1:4) pc_pre(:,5) 1-pc_pre(:,6:end)]; 
    pl_end=[1-pc_end(:,1:4) pc_end(:,5) 1-pc_end(:,6:end)]; 
    
    ave_ppl(i,:)=nanmean(pl_pre); 
    ave_epl(i,:)=nanmean(pl_end); 
end
ave_ppl=ave_ppl*100; 
ave_epl=ave_epl*100;
% plot
figure; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_ppl', 'color', [0.8 0.8 0.8]); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_ppl),'k', 'linewidth', 3);
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5],ave_epl', 'color', [171 187 232]./255); hold on; 
plot([-1.5 -1 -.5 -.25 0 .25 .5 1 1.5], mean(ave_epl),'color',[68 104 204]./255, 'linewidth', 3);
hold off; 
box off; 
ylim([0 100]);
xlim([-1.75 1.75]); 
%% figure 7f
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for i=1:6
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(k+1,:)=[vnsANALYSIS(i+32).noVNSdata(end-k).D.tcorr];
        pc(k+4,:)=[vnsANALYSIS(i+32).VNSdata(end-k).D.tcorr];
    end
    pleft=[1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
halfoct=halfoct*100; 
quartoct=quartoct*100; 
halfoct_ave=[nanmean(halfoct(:,1:3),2) nanmean(halfoct(:,end-2:end),2)];
quartoct_ave=[nanmean(quartoct(:,1:3),2) nanmean(quartoct(:,end-2:end),2)];
clearvars -except quartoct_ave halfoct_ave shamind expind
% plot
figure;
plot([1 2], quartoct_ave, 'color', [0.8 0.8 0.8]); hold on; 
plot([.75 2.25], mean(quartoct_ave), '.', 'markersize',20); 
plot([3 4], halfoct_ave, 'color', [0.8 0.8 0.8]); hold on; 
plot([2.75 4.25], mean(halfoct_ave), '.', 'markersize',20); 
xlim([0.5 4.5]); ylim([0 120]); 
set(gcf,'color','w')
box off;
%stats
[~,pval_quart]=ttest(quartoct_ave(:,1), quartoct_ave(:,2));
[~,pval_half]=ttest(halfoct_ave(:,1), halfoct_ave(:,2));
%% figure 7g
clearvars
load('ALL_VNS_BEHAVIOR.mat');  
for i=1:6
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(k+1,:)=[vnsANALYSIS(i+32).noVNSdata(end-k).D.tcorr];
        pc(k+4,:)=[vnsANALYSIS(i+32).VNSdata(end-k).D.tcorr];
    end
    pleft=[1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        quartoct(i,k)=nanmean(pleftnorm(k,[4 6]));
        halfoct(i,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
halfoct_ave=[nanmean(halfoct(:,1:3),2) nanmean(halfoct(:,end-2:end),2)]*100;
halfoct_ave(:,3)=halfoct_ave(:,2)-halfoct_ave(:,1); 
quartoct_ave=[nanmean(quartoct(:,1:3),2) nanmean(quartoct(:,end-2:end),2)]*100;
quartoct_ave(:,3)=quartoct_ave(:,2)-quartoct_ave(:,1);
for i=11:17
    clear pleft cn pc pleftnorm
    for k=0:2
        pc(k+1,:)=[vnsANALYSIS(i).noVNSdata(end-k).D.rawcorr]./[vnsANALYSIS(i).noVNSdata(end-k).D.ttot];
        pc(k+4,:)=[vnsANALYSIS(i).VNSdata(end-k).D.rawcorr]./[vnsANALYSIS(i).VNSdata(end-k).D.ttot]; 
    end
    pleft=[1-pc(:,1:4), pc(:,5), 1-pc(:,6:end)];  
    cn=mean(pleft(1:3,5));
    for k=1:size(pleft,1)
        clear diff
        diff=pleft(k,5)-cn;
        pleftnorm(k,:)=(pleft(k,:)-diff)+(1-cn);
        exp_quartoct(i-10,k)=nanmean(pleftnorm(k,[4 6]));
        exp_halfoct(i-10,k)=nanmean(pleftnorm(k,[3 7]));
    end
end
exp_halfoct_ave=[nanmean(exp_halfoct(:,1:3),2) nanmean(exp_halfoct(:,end-2:end),2)]*100;
exp_halfoct_ave(:,3)=exp_halfoct_ave(:,2)-exp_halfoct_ave(:,1); 
exp_quartoct_ave=[nanmean(exp_quartoct(:,1:3),2) nanmean(exp_quartoct(:,end-2:end),2)]*100;
exp_quartoct_ave(:,3)=exp_quartoct_ave(:,2)-exp_quartoct_ave(:,1);
% plot
figure;
plotSpread({exp_quartoct_ave(:,3), quartoct_ave(:,3), exp_halfoct_ave(:,3), halfoct_ave(:,3)}); 
box off; 
set(gcf,'color','w');
set(gca, 'fontsize',12); 
ylabel('Normalized reported center'); 
%stats
[~,pval_quart]=ttest2(quartoct_ave(:,3), exp_quartoct_ave(:,3),'tail', 'right');
[~,pval_half]=ttest2(halfoct_ave(:,3), exp_halfoct_ave(:,3),'tail', 'right');

%% figure 7h
clearvars
load('ALL_VNS_BEHAVIOR.mat');
for j=1:6
    clear b1pc b1dc
    for i=0:2
        b1pc(i+1,:)=vnsANALYSIS(j+32).noVNSdata(end-i).acutepcorrall(1);
        b1dc(i+1,:)=vnsANALYSIS(j+32).VNSdata(end-i).acutepcorrall(1);
    end
    block1(j,:)=[nanmean(b1pc) nanmean(b1dc)];
    [~,pval.b1pc(j,:)]=ttest(b1pc,b1dc);
end
% plot
figure; 
plot([1 2], block1*100, 'color',[0.8 0.8 0.8]); hold on;
plot([0.75 2.25], nanmean(block1*100),'k.','markersize',20);
ylim([20 100]);
box off; 
set(gcf, 'color','w');
set(gca, 'fontsize',12);
% stats
[~,p]=ttest(block1(:,1), block1(:,2)); 

%% figure 7i
clearvars
load('ALL_VNS_BEHAVIOR.mat');
for j=1:6
    clear b1pc b1dc
    for i=0:2
        b1pc(i+1,:)=vnsANALYSIS(j+32).noVNSdata(end-i).acutepcorrall(1);
        b1dc(i+1,:)=vnsANALYSIS(j+32).VNSdata(end-i).acutepcorrall(1);
        clear x1 vals corr choice
        x1=vnsANALYSIS(j+32).noVNSdata(end-i).IND(2,1);
        vals=vnsANALYSIS(j+32).noVNSdata(end-i).A(x1:end,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        choice=numel(find(vals(:,7)==1|vals(:,7)==2|vals(:,7)==3|vals(:,7)==4)); 
        b2pc(i+1,:)=corr./choice;
        clear x1 vals corr choice
        x1=vnsANALYSIS(j+32).VNSdata(end-i).IND(2,1);
        vals=vnsANALYSIS(j+32).VNSdata(end-i).A(x1:end,:);
        corr=numel(find(vals(:,7)==1|vals(:,7)==2)); 
        choice=numel(find(vals(:,7)==1|vals(:,7)==2|vals(:,7)==3|vals(:,7)==4)); 
        b2dc(i+1,:)=corr./choice; 
    end
    block1(j,:)=[nanmean(b1pc) nanmean(b1dc)];
    block2(j,:)=[nanmean(b2pc) nanmean(b2dc)];
    [~,pval.b1pc(j,:)]=ttest(b1pc,b1dc);
end
block1(:,3)=block1(:,2)-block1(:,1);
block2(:,3)=block2(:,2)-block2(:,1);
[R,p]=corrcoef(block1(:,3),block2(:,3));
pfit=polyfit(block1(:,3),block2(:,3),1);
x=[-.15 .25];
y=polyval(pfit,x);
%plot
figure; 
plot(block1(:,3)*100, block2(:,3)*100,'k.','markersize',20); hold on; 
plot(x*100,y*100,'r--'); 
ylim([-15 25]); xlim([-15 25]); 
box off; 
set(gcf, 'color','w');
