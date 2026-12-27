clc;
clear;
close all;

%% Circular cylinder flow: FD-CPOD (MATLAB R2021a or later)
% Vorticity snapshots: 52 rows in y, 116 columns in x, 151 time steps.
load('VORTALL.mat','VORTALL');

ranks = [5 10 15];       % Rows in Fig. 6 and panels in Fig. 13
dt = 0.2;                % Dimensionless time step
savePNG = false;         % Export figures to the current folder at 600 dpi

%% Sampling grid and near-wake probe P1
xFull = linspace(-1,8,449);
yFull = linspace(-2,2,199);
x = xFull(round(linspace(1,449,116)));
y = yFull(round(linspace(1,199,52)));
[X,Y] = meshgrid(xFull,yFull);
% P1 targets (2,0). Use the lower of the two equidistant centerline rows.
probe = sub2ind([52 116],26,39);

%% One-sided, Parseval-weighted spectrum of the fluctuations
nt = size(VORTALL,2);
nf = floor(nt/2);
tau = (0:nt-1)*dt;
St = (1:nf)/(nt*dt);
omega = VORTALL - mean(VORTALL,2);
Q = fft(omega,[],2)/sqrt(nt);
% All 75 positive bins have a conjugate partner in the 151-snapshot record.
Q = sqrt(2)*Q(:,2:nf+1);

%% FD-CPOD and maximum-amplitude phase normalization
[Phi,S,V] = svd(Q,'econ');
Ek = diag(S).^2 / norm(Q,'fro')^2;
CER = cumsum(Ek);
r95 = find(CER>=0.95,1);
r99 = find(CER>=0.99,1);
fprintf('Modes for 95%% CER: %d\nModes for 99%% CER: %d\n',r95,r99);

[~,anchor] = max(abs(Phi),[],1);
idx = sub2ind(size(Phi),anchor,1:nf);
rotation = exp(-1i*angle(Phi(idx)));
Phi = Phi.*rotation;
A = conj(rotation(:)).*(S*V');  % Counter-rotate to preserve Phi*A.

%% Original and reconstructed spectra and time histories at P1
% Column j of A corresponds to St(j). Row 1 of spectra is the original.
spectra = zeros(1+numel(ranks),nf);
spectra(1,:) = Q(probe,:);
for j = 1:numel(ranks)
    k = ranks(j);
    spectra(j+1,:) = Phi(probe,1:k)*A(1:k,:);
end
amplitude = abs(spectra)*sqrt(2/nt);
phase = angle(spectra);
% Align only small differences across the phase cut for display.
delta = phase - phase(1,:);
wrapped = angle(exp(1i*delta));
crossed = abs(delta)>pi & abs(wrapped)<=0.20;
aligned = phase(1,:) + wrapped;
phase(crossed) = aligned(crossed);

positive = spectra(2:end,:)/sqrt(2);
F = [zeros(numel(ranks),1), positive, conj(fliplr(positive))];
reconstructed = real(ifft(F,[],2))*sqrt(nt);
original = omega(probe,:);

%% Fig. 4(d) - Modal energy and cumulative energy ratio
f = canvas('Fig4d_Cylinder',8,5.6);
ax = panel(f,[1.08 .98 5.87 4.42],9);
k = 1:20;
yyaxis(ax,'left');
bar(ax,k,Ek(k),.72,'FaceColor',[.5 .5 .5],'EdgeColor','none');
ylim(ax,[0 1.04]); yticks(ax,0:.2:1);
ylabel(ax,'{\it E}_{\it k}'); ax.YAxis(1).Color = [0 0 0];
yyaxis(ax,'right');
plot(ax,k,CER(k),'r--o','MarkerFaceColor','w','MarkerSize',3.2,'LineWidth',.9);
ylim(ax,[0 1.04]); yticks(ax,0:.2:1);
ylabel(ax,'CER'); ax.YAxis(2).Color = [1 0 0];
xlim(ax,[.25 20.75]); xticks(ax,[1 5 10 15 20]);
xlabel(ax,'Mode number {\it k}');
finish(f,savePNG);

%% Fig. 6 - Vorticity amplitude and phase spectra
n = numel(ranks);
f = canvas('Fig6_Cylinder',15.6,5.65*n+.80);
marks = [1 2 4 6 9 15 24 39 64];
for i = 1:n
    bottom = (n-i)*5.65;
    ax = panel(f,[1.37 bottom+1.38 6.15 3.96],8.5);
    [h0,h1] = compareP1(ax,St,amplitude(1,:),amplitude(i+1,:),marks);
    set(ax,'XScale','log','YScale','log');
    xlim(ax,[.03 2.6]); xticks(ax,[.1 1]);
    ylim(ax,[1e-4 10]); yticks(ax,[1e-3 1e-1 10]);
    xlabel(ax,'{\it St}'); ylabel(ax,'Vorticity amplitude (s^{-1})');
    if i==1, sharedKey(f,h0,h1); end
    letter(f,3.9,bottom,2*i-1);

    ax = panel(f,[9.05 bottom+1.38 6.25 3.96],8.5);
    compareP1(ax,St,phase(1,:),phase(i+1,:),marks);
    set(ax,'XScale','log'); xlim(ax,[.03 2.6]); xticks(ax,[.1 1]);
    ylim(ax,[-pi-.25 pi+.25]); yticks(ax,(-2:2)*pi/2);
    yticklabels(ax,{'-\pi','-\pi/2','0','\pi/2','\pi'});
    xlabel(ax,'{\it St}'); ylabel(ax,'Phase (rad)');
    letter(f,11.7,bottom,2*i);
end
finish(f,savePNG);

%% Fig. 7 - Real and imaginary parts of the first four spatial modes
% Interpolation is used for display only. The decomposition uses 6032 points.
f = canvas('Fig7_Cylinder',15.6,16.8);
parts = {'Real','Imag'};
cmap = cylinderColors();
for k = 1:4
    [iy0,ix0] = ind2sub([52 116],anchor(k));
    x0 = x(ix0); y0 = y(iy0);
    mode = reshape(Phi(:,k),52,116);
    bottom = (4-k)*4.2;
    for side = 1:2
        left = (side-1)*7.8;
        if side==1, field = real(mode); else, field = imag(mode); end
        Z = interp2(x,y,field,X,Y,'linear');
        pos = [left+.82 bottom+1.26 5.58 2.48];
        ax = panel(f,pos,8);
        pcolor(ax,X,Y,Z); shading(ax,'interp'); colormap(ax,cmap);
        caxis(ax,[-.04 .04]);
        peak = max(abs(Z(:)));
        levels = linspace(max(peak/12,.004),min(.92*peak,.04),5);
        contour(ax,X,Y,Z,levels,'--k','LineWidth',.55);
        contour(ax,X,Y,Z,-fliplr(levels),'-k','LineWidth',.55);
        plot(ax,[-1 8],[y0 y0],'--','Color',[.3 .3 .3],'LineWidth',.65);
        rectangle(ax,'Position',[-.5 -.5 1 1],'Curvature',[1 1], ...
            'FaceColor',[.3 .3 .3],'EdgeColor','k','LineWidth',.85);
        plot(ax,x0,y0,'ko','MarkerSize',3.2,'MarkerFaceColor','w','LineWidth',.85);
        axis(ax,'equal'); xlim(ax,[-1 8]); ylim(ax,[-2 2]);
        xticks(ax,-1:8); yticks(ax,-2:2);
        xlabel(ax,'{\it x / D}'); ylabel(ax,'{\it y / D}');
        title(ax,parts{side},'FontSize',9,'FontWeight','normal');
        cb = colorbar(ax);
        cb.Units = 'centimeters';
        cb.Position = [left+6.62 bottom+1.26 .28 2.48];
        cb.Ticks = -.04:.02:.04;
        cb.FontName = 'Times New Roman'; cb.FontSize = 8;
        ax.Position = pos;
        letter(f,left+3.9,bottom,2*(k-1)+side);
    end
end
finish(f,savePNG);

%% Fig. 13 - Full-record vorticity fluctuations
f = canvas('Fig13_Cylinder',15.6,5.65*ceil(n/2)+.8);
for i = 1:n
    left = 7.8*mod(i-1,2);
    if i==n && mod(n,2)==1, left = 3.9; end
    bottom = 5.65*(ceil(n/2)-ceil(i/2));
    ax = panel(f,[left+1.14 bottom+1.38 6.36 4.02],8.5);
    [h0,h1] = compareP1(ax,tau,original,reconstructed(i,:), ...
        [9 22 34 47 60 72 85 98 110 123 136 149]);
    xlim(ax,[0 30]); xticks(ax,0:5:30);
    ylim(ax,[-3.5 3.5]); yticks(ax,-3:3);
    xlabel(ax,'{\it \tau}'); ylabel(ax,'Vorticity (s^{-1})');
    if i==1, sharedKey(f,h0,h1); end
    letter(f,left+3.9,bottom,i);
end
finish(f,savePNG);

%% Local functions
function [h0,h1] = compareP1(ax,t,ref,rec,marks)
h0 = plot(ax,t,ref,'k-','LineWidth',1.35);
h1 = plot(ax,t,rec,'b-o','LineWidth',.95,'MarkerIndices',marks, ...
    'MarkerSize',3.5,'MarkerFaceColor','w');
grid(ax,'on');
end

function cmap = cylinderColors()
knots = [1 18 27 32 33 38 48 64];
rgb = [0 1 1;0 1 1;0 0 1;1 1 1;1 1 1;1 0 0;1 1 0;1 1 0];
cmap = double(single(interp1(knots,rgb,1:64,'linear')));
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
