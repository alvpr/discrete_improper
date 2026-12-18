function drawFigure(number,data,out)
%DRAWFIGURE Draw a paper figure and export PNG and vector PDF versions.
if nargin<3, out = fullfile(fileparts(mfilename('fullpath')),'results'); end
if ~isfolder(out), mkdir(out); end
height = 540;
if number==1, height=355; end
f = figure('Visible','off','Color','white','Position',[60 60 785 height]);
cleanup = onCleanup(@() close(f));
ax = axes(f,'FontName','Times New Roman','FontSize',15,'Box','on');
hold(ax,'on')
colors = [0 .37 .68; .84 .25 .09; .94 .61 .02; .5 .17 .58; ...
          .35 .59 .10; .05 .62 .85; .64 .04 .17];
switch number
    case 1
        diagram(ax)
    case 2
        regions(ax,data,colors)
    case 3
        % Dotted vertical segments mark the area used in L_1,G(c).
        x = data.snrDB; y = data.curves;
        plot(ax,[x;x],y([1 4],:),'k:','HandleVisibility','off')
        markers = 'osdv^<>';
        for j=1:7
            plot(ax,x,y(j,:),'--','Color',colors(j,:),'Marker',markers(j), ...
                'LineWidth',1.1,'MarkerSize',6,'DisplayName',data.labels(j))
        end
        plot(ax,nan,nan,'k:','DisplayName','L_{1,G}(c)')
        legend(ax,'Location','northwest','NumColumns',3,'FontSize',12)
        xlabel(ax,'SNR_1 (dB)'); ylabel(ax,'I (bps/Hz)')
        axis(ax,[0 30 0 7])
    case 4
        markers = 'os^v';
        for j=1:4
            plot(ax,data.snrDB,log10(data.SER(j,:)),'--','Marker',markers(j), ...
                'Color',colors(j,:),'LineWidth',1.1,'MarkerSize',7, ...
                'DisplayName',data.labels(j))
        end
        legend(ax,'Location','south','FontSize',13)
        xlabel(ax,'SNR_1 (dB)'); ylabel(ax,'log_{10}(SER)')
        axis(ax,[0 15 -3 0])
end
if number~=1
    grid(ax,'on')
    set(ax,'XMinorGrid','on','YMinorGrid','on','GridAlpha',.25, ...
        'MinorGridAlpha',.15,'GridLineStyle',':')
end
base = fullfile(out,sprintf('Fig%d',number));
exportgraphics(ax,[base '.pdf'],'ContentType','vector','BackgroundColor','white')
exportgraphics(ax,[base '.png'],'Resolution',200,'BackgroundColor','white')
end

function diagram(ax)
axis(ax,'equal'); axis(ax,[-1.4 6.4 -2.35 2.35]); axis(ax,'off')
font = {'HorizontalAlignment','center','FontName','Times New Roman','FontSize',19};
for k=1:2
    s = 3-2*k;
    y = 1.35*s;
    rectangle(ax,'Position',[4.6 y-.4 .8 .8],'Curvature',[1 1],'LineWidth',1.3)
    text(ax,5,y+.7*s,sprintf('User %d',k),font{:})
    quiver(ax,.6,.16*s,3.8,1.03*s,0,'Color','k','LineWidth',2,'MaxHeadSize',.18)
    text(ax,2.4,.95*s,sprintf('H_%d',k),font{:},'Rotation',s*15)
end
rectangle(ax,'Position',[-.4 -.4 .8 .8],'Curvature',[1 1],'LineWidth',1.3)
text(ax,0,-.8,'(X_1 + X_2)',font{:})
end

function regions(ax,data,colors)
% User 1 labels start in the upper left and proceed clockwise.
a = data.x1([3 4 2 1]);
W = a.'+data.x2;
P = [real(W(:)) imag(W(:))];
labels = repmat((1:4)',4,1);
% Clip each pair's perpendicular bisector to points no farther from
% the pair than from any other site. Suppress edges within one label.
for i=1:15
    for j=i+1:16
        if labels(i)==labels(j), continue, end
        mid = (P(i,:)+P(j,:))/2;
        v = (P(j,:)-P(i,:))*[0 1;-1 0];
        u = 2*(P-P(i,:))*v.';
        w = sum((P-mid).^2,2)-sum((P(i,:)-mid).^2);
        if any(abs(u)<1e-12 & w < -1e-10), continue, end
        neg = u < -1e-12; pos = u > 1e-12;
        lo = max([-20;w(neg)./u(neg)]);
        hi = min([20;w(pos)./u(pos)]);
        if lo>=hi, continue, end
        seg = mid+[lo;hi]*v;
        plot(ax,seg(:,1),seg(:,2),'k-','LineWidth',1.3)
    end
end
palette = colors([4 1 2 3],:);
for k=1:4
    scatter(ax,real(W(k,:)),imag(W(k,:)),40,palette(k,:),'filled')
end
xy = [-.9 1;1.22 .49;1.15 -1.02;-1.38 -.69];
for k=1:4
    text(ax,xy(k,1),xy(k,2),sprintf('R_{1%d}',k),'FontSize',15)
end
axis(ax,'equal');axis(ax,[-2 2 -1.5 1.5]); xlabel(ax,'Re');ylabel(ax,'Im')
end
