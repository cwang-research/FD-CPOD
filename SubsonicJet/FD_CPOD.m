clc;
clear;
close all;

%% FD-CPOD of an axisymmetric subsonic jet
% Pressure p(time,radius,axial), coordinates x/D and r/D, time step dt.
load('jet_data/jetLES.mat','p','x','r','dt');

ranks = [30 150 300];
Ma = 0.4;
savePNG = false;  % Export figures at 600 dpi

%% Grid and frequency coordinates
[nt,nr,nx] = size(p);
nf = floor(nt/2);
rankFD = max(ranks);
nRanks = numel(ranks);
tau = (0:nt-1)*double(dt);
St = (1:nf)/(nt*double(dt)*Ma);

% P1 in the near-field shear layer.
X = double(x);
R = double(r);
if isvector(X) && isvector(R)
    [X,R] = meshgrid(X,R);
elseif isequal(size(X),[nx,nr]) && nx ~= nr
    X = X.';
    R = R.';
end
probe = sub2ind([nr,nx],max(1,floor(0.2*nr)),max(1,floor(0.2*nx)));

%% Full-record unitary DFT. Remove the temporal mean and omit the DC bin.
P = reshape(double(p),nt,[]).';
clear p
P = P - mean(P,2);
original = P(probe,:);
Q = fft(P,[],2);
clear P
w = sqrt(2)*ones(1,nf);
if mod(nt,2)==0, w(end) = 1; end  % Unpaired Nyquist bin
Q = Q(:,2:nf+1).*(w/sqrt(nt));

%% Complex spatial modes from the frequency-domain Gram matrix.
G = Q'*Q;
[V,lambda] = eig((G+G')/2,'vector');
[lambda,order] = sort(real(lambda),'descend');
Phi = (Q*V(:,order(1:rankFD)))./sqrt(lambda(1:rankFD)).';
clear G V
% Fix the phase at each maximum-amplitude point before projection.
[~,anchor] = max(abs(Phi),[],1);
idx = sub2ind(size(Phi),anchor,1:rankFD);
Phi = Phi.*exp(-1i*angle(Phi(idx)));
A = Phi'*Q;
% Normalize by the full fluctuation energy, independent of the plotted ranks.
lambda = max(lambda,0);
Ek = lambda/sum(lambda);
CER = cumsum(Ek);
r95 = find(CER>=0.95,1);
r99 = find(CER>=0.99,1);
fprintf('FD-CPOD ranks at 95%% and 99%% CER: %d and %d\n',r95,r99);

%% All ranks use the same ordered basis and the same probe.
spectra = zeros(nRanks+1,nf);
spectra(1,:) = Q(probe,:);
clear Q
fprintf('P1 (x/D, r/D) = (%.3f, %.3f)\n',X(probe),R(probe));
for j = 1:nRanks
    k = ranks(j);
    spectra(j+1,:) = Phi(probe,1:k)*A(1:k,:);
    fprintf('Rank %d: retained energy = %.2f%%\n',k,100*CER(k));
end

% Restore the two-sided spectra at P1. DC stays zero for fluctuations.
F = zeros(nRanks,nt);
F(:,2:nf+1) = spectra(2:end,:).*sqrt(nt)./w;
F(:,nf+2:end) = conj(F(:,ceil(nt/2):-1:2));
if mod(nt,2)==0, F(:,nf+1) = real(F(:,nf+1)); end
reconstructed = real(ifft(F,[],2));

%% Logarithmic RMS amplitudes and sampled phases are for display only.
band = [max(0.01,St(1)),min(2.5,St(end))];
amp = abs(spectra).*w/sqrt(nt);
edges = logspace(log10(band(1)),log10(band(2)),56);
centers = sqrt(edges(1:end-1).*edges(2:end));
bins = discretize(St,edges);
rmsAmp = nan(nRanks+1,55);
for j = 1:55
    inBin = bins==j;
    if any(inBin), rmsAmp(:,j) = sqrt(mean(amp(:,inBin).^2,2)); end
end
keep = isfinite(rmsAmp(1,:));
sample = phasePeaks(St,amp(1,:),band);
phase = angle(spectra(:,sample));
% Shift equivalent phases near the branch cut without changing the data.
near = phase(1,:) + angle(exp(1i*(phase(2:end,:)-phase(1,:))));
use = abs(near)<=1.08*pi;
aligned = phase(2:end,:);
aligned(use) = near(use);
phase(2:end,:) = aligned;

%% Fig. 8(d): normalized modal energy and cumulative energy ratio.
f = canvas('Fig8d',8,5.6);
ax = panel(f,[1.16 .98 5.75 4.40],9);

k = 1:min(40,numel(Ek));
yyaxis(ax,'left');
bar(ax,k,Ek(k),0.68,'FaceColor',[.5 .5 .5],'EdgeColor','none');
ax.YAxis(1).Color = [0 0 0];
ylim(ax,[0 max(.25,ceil(1.08*Ek(1)*20)/20)]);
if Ek(1)<=.23, yticks(ax,0:.05:.25); end
ylabel(ax,'{\it E}_{\it k}');
yyaxis(ax,'right');
plot(ax,k,CER(k),'r--o','MarkerFaceColor','w','MarkerSize',2.4,'LineWidth',.9);
ax.YAxis(2).Color = [1 0 0];
ylim(ax,[0 1.04]); yticks(ax,0:.2:1); ylabel(ax,'CER');
xlim(ax,[.3 k(end)+.7]); xticks(ax,unique([1 10:10:k(end) k(end)]));
xlabel(ax,'Mode number {\it k}');
finish(f,savePNG);

%% Fig. 10: amplitude (left) and phase (right), increasing rank by row.
denom = '/(\rho_\infty U_j^2)$';
freq = centers(keep);
markers = unique(round(linspace(min(4,numel(freq)),max(1,numel(freq)-1),10)));
for first = 1:3:nRanks
    rows = first:min(first+2,nRanks);
    n = numel(rows);
    f = canvas(sprintf('Fig10_%d',ceil(first/3)),15.6,5.65*n+.8);
    for i = 1:n
        j = rows(i)+1;
        y = (n-i)*5.65;
        ax = panel(f,[1.30 y+1.38 6.17 3.96],8.5);
        set(ax,'XScale','log','YScale','log'); hold(ax,'on');
        plot(ax,St,amp(1,:),'Color',[.86 .86 .86],'LineWidth',.4);
        h0 = plot(ax,freq,rmsAmp(1,keep),'k-','LineWidth',1.4);
        h1 = plot(ax,freq,rmsAmp(j,keep),'b-o','LineWidth',1, ...
            'MarkerIndices',markers,'MarkerSize',3.2,'MarkerFaceColor','w');
        ylim(ax,[1e-6 1e-3]); ylabel(ax,['$|\hat{p}^{\prime}|' denom],'Interpreter','latex');
        frequencyAxis(ax,band);
        if i==1, sharedKey(f,h0,h1); end
        letter(f,3.9,y,2*i-1);

        ax = panel(f,[8.97 y+1.38 6.32 3.96],8.5);
        set(ax,'XScale','log'); hold(ax,'on');
        yline(ax,[-pi pi],':','Color',[.75 .75 .75],'LineWidth',.55);
        plot(ax,St(sample),phase(1,:),'k.-','LineWidth',1.3,'MarkerSize',8);
        plot(ax,St(sample),phase(j,:),'b-o','LineWidth',.9, ...
            'MarkerSize',3.5,'MarkerFaceColor','w');
        ylim(ax,1.12*pi*[-1 1]); yticks(ax,(-2:2)*pi/2);
        yticklabels(ax,{'-\pi','-\pi/2','0','\pi/2','\pi'});
        ylabel(ax,'Phase (rad)'); frequencyAxis(ax,band);
        letter(f,11.7,y,2*i);
    end
    finish(f,savePNG);
end

%% Fig. 11: real and imaginary parts, with one common horizontal color scale.
xLim = [min(X(:)) max(X(:))]; rLim = [min(R(:)) max(R(:))];
[~,lipIndex] = min(abs(R(:,1)-.5));
lip = R(lipIndex,1);
height = 6.66*diff(rLim)/diff(xLim);
pitch = height+1.76;
f = canvas('Fig11',15.6,4*pitch+1.12);
v = linspace(0,1,128).';
cmap = [1-(1-v).*[.97 .75 .22]; 1-v.*[.12 .90 .94]];
colormap(f,cmap);
strip = panel(f,[3.93 4*pitch+.13 7.74 .35],7.5);
imagesc(strip,[-.03 .03],[0 1],repmat(linspace(-.03,.03,256),2,1));
xlim(strip,[-.03 .03]); ylim(strip,[0 1]); caxis(strip,[-.03 .03]);
set(strip,'XAxisLocation','top','YTick',[],'XTick',[-.03 0 .03], ...
    'XTickLabel',{'-0.03','0','0.03'},'TickLength',[0 0],'Box','on');
parts = {'Real','Imag'};
for k = 1:4
    mode = reshape(Phi(:,k),nr,nx);
    y = (4-k)*pitch;
    for side = 1:2
        left = 7.8*(side-1);
        ax = panel(f,[left+.90 y+1.26 6.66 height],7.5);
        if side==1, field = real(mode); else, field = imag(mode); end
        pcolor(ax,X,R,field); shading(ax,'interp'); hold(ax,'on');
        caxis(ax,[-.03 .03]);
        plot(ax,xLim,[lip lip],'--','Color',[.3 .3 .3],'LineWidth',.6);
        plot(ax,X(anchor(k)),R(anchor(k)),'ko','MarkerSize',2.8, ...
            'MarkerFaceColor','w','LineWidth',.8);
        xlim(ax,xLim); ylim(ax,rLim); daspect(ax,[1 1 1]);
        xticks(ax,0:5:20); yticks(ax,0:3);
        xlabel(ax,'{\it x / D}'); ylabel(ax,'{\it r / D}');
        title(ax,parts{side},'FontSize',8.5,'FontWeight','normal');
        letter(f,left+3.9,y,2*(k-1)+side);
    end
end
finish(f,savePNG);

%% Fig. 14: two panels above a centered third panel, in the same rank order.
show = tau<=50;
marks = unique(round(linspace(min(12,nnz(show)),max(1,nnz(show)-2),16)));
for first = 1:3:nRanks
    rows = first:min(first+2,nRanks);
    n = numel(rows);
    f = canvas(sprintf('Fig14_%d',ceil(first/3)),15.6,5.65*ceil(n/2)+.8);
    for i = 1:n
        left = 7.8*mod(i-1,2);
        if i==n && mod(n,2)==1, left = 3.9; end
        y = 5.65*(ceil(n/2)-ceil(i/2));
        ax = panel(f,[left+1.48 y+1.38 6.01 3.96],8.5);
        hold(ax,'on');
        h0 = plot(ax,tau(show),original(show),'k-','LineWidth',1.4);
        h1 = plot(ax,tau(show),reconstructed(rows(i),show),'b-o', ...
            'LineWidth',1,'MarkerSize',3.2,'MarkerFaceColor','w','MarkerIndices',marks);
        xlim(ax,[0 50]); xticks(ax,0:10:50); ylim(ax,[-.015 .015]);
        yticks(ax,-.015:.005:.015); grid(ax,'on');
        xlabel(ax,'{\it \tau}'); ylabel(ax,['$p^{\prime}' denom],'Interpreter','latex');
        if i==1, sharedKey(f,h0,h1); end
        letter(f,left+3.9,y,i);
    end
    finish(f,savePNG);
end

%% Local functions
function sample = phasePeaks(St,amplitude,band)
% Use the original signal to select the same frequencies at every rank.
edges = logspace(log10(band(1)),log10(band(2)),31);
sample = zeros(1,30);
for j = 1:30
    lo = edges(j); hi = edges(j+1);
    window = lo*(hi/lo).^[.2 .8];
    bins = find(St>=window(1) & St<=window(2));
    if isempty(bins)
        bins = find(St>=lo & (St<hi | (j==30 & St<=hi)));
    end
    if isempty(bins)
        [~,sample(j)] = min(abs(St-sqrt(lo*hi)));
    else
        [~,idx] = max(amplitude(bins));
        sample(j) = bins(idx);
    end
end
sample = unique(sample,'stable');
end

function f = canvas(name,w,h)
f = figure('Name',name,'Color','w','Units','centimeters','Position',[2 2 w h], ...
    'PaperUnits','centimeters','PaperSize',[w h],'PaperPosition',[0 0 w h]);
end

function ax = panel(f,pos,sz)
ax = axes('Parent',f,'Units','centimeters','Position',pos,'NextPlot','add', ...
    'FontName','Times New Roman','FontSize',sz,'Box','on','LineWidth',.65, ...
    'TickDir','in','Layer','top','GridAlpha',.16,'XMinorGrid','off','YMinorGrid','off');
end

function frequencyAxis(ax,band)
xlim(ax,band); xticks(ax,[.01 .1 1]); xlabel(ax,'{\it St}'); grid(ax,'on');
end

function sharedKey(f,h0,h1)
key = legend([h0 h1],{'Original','FD-CPOD'},'Orientation','horizontal', ...
    'FontName','Times New Roman','FontSize',8.2,'Box','off','Units','centimeters');
key.ItemTokenSize = [18 9];
drawnow
p = key.Position;
key.Position = [(f.Position(3)-p(3))/2 f.Position(4)-.73 p(3:4)];
end

function letter(f,x,y,k)
pos = [x-.5 y 1 .47]./f.Position([3 4 3 4]);
annotation(f,'textbox',pos, ...
    'String',sprintf('(%c)',96+k),'FontName','Times New Roman','FontSize',9, ...
    'HorizontalAlignment','center','VerticalAlignment','middle','Margin',0,'EdgeColor','none');
end

function finish(f,savePNG)
if savePNG, print(f,[f.Name '.png'],'-dpng','-r600'); end
end
