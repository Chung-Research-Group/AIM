function grid = make_grid(parent, heights, widths)
%MAKE_GRID A white layout for related controls inside an AIM workspace.
    if nargin < 3
        widths = {'1x'};
    end
    grid = uigridlayout(parent, [numel(heights) numel(widths)]);
    grid.RowHeight = heights;
    grid.ColumnWidth = widths;
    grid.Padding = [0 0 0 0];
    grid.RowSpacing = 6;
    grid.ColumnSpacing = 6;
    grid.BackgroundColor = [1 1 1];
end
