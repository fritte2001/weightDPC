function addZoom(ax,zoomXlim,zoomYlim,pos,size,axisOn,gridOn)
    hold on;
    hold(ax,'on')

    rectangle(ax,'Position',[zoomXlim(1), zoomYlim(1),diff(zoomXlim), diff(zoomYlim)]);

    axPos  = ax.Position;
    xlimit = ax.XLim;
    ylimit = ax.YLim;
    % Normalize position relative to the whole figure size
    xposNorm = ((pos(1) - xlimit(1)) / (xlimit(2) - xlimit(1)) * axPos(3) + axPos(1));
    yposNorm = ((pos(2) - ylimit(1)) / (ylimit(2) - ylimit(1)) * axPos(4) + axPos(2));
    xlimNorm = ((zoomXlim - xlimit(1)) / (xlimit(2) - xlimit(1)) * axPos(3) + axPos(1));
    ylimNorm = ((zoomYlim - ylimit(1)) / (ylimit(2) - ylimit(1)) * axPos(4) + axPos(2));
    % Normalize size relative to the whole figure size
    xsizeNorm = size(1) / (xlimit(2) - xlimit(1)) * axPos(3);
    ysizeNorm = size(2) / (ylimit(2) - ylimit(1)) * axPos(4);
   
    if ((zoomXlim(1)+zoomXlim(2))/2>pos(1))&&((zoomXlim(1)+zoomXlim(2))/2<(pos(1)+size(1)))
        annotation('arrow', [xposNorm + xsizeNorm/2, (xlimNorm(1)+xlimNorm(2))/2], [yposNorm+ysizeNorm, ylimNorm(1)],'Color', 'k', 'LineWidth', 1);
    else
        if zoomXlim(2)>pos(1)
            annotation('arrow', [xposNorm + xsizeNorm, xlimNorm(1)], [yposNorm+ 0.5*ysizeNorm, sum(ylimNorm)/2],'Color', 'k', 'LineWidth', 1);
        else
            annotation('arrow', [xposNorm, xlimNorm(2)], [yposNorm+ 0.5*ysizeNorm, sum(ylimNorm)/2],'Color', 'k', 'LineWidth', 1);
        end
    end

    pos = [xposNorm, yposNorm];
    size = [xsizeNorm,ysizeNorm];
    inset_ax = axes('Position',[pos, size]);
    box on;
    hold on;
    lines = findall(ax,'Type','line');
    data = arrayfun(@(h) struct('X', h.XData, 'Y', h.YData), lines);
    for i = length(lines):-1:1
    plot(lines(i).XData, lines(i).YData, ...
         'Color',      lines(i).Color, ...
         'LineStyle',  lines(i).LineStyle, ...
         'LineWidth',  lines(i).LineWidth, ...
         'Marker',     lines(i).Marker, ...
         'MarkerSize', lines(i).MarkerSize);
    end
    xlim(zoomXlim);
    ylim(zoomYlim);
    
    if axisOn
    else
        set(gca, 'XTickLabel', [], 'YTickLabel', []);
    end

    if gridOn
        grid on;
    end
    
end