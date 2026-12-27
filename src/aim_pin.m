function aim_pin(grid, panel)
%AIM_PIN Reserve enough space for every row, including multiline equations.
    if nargin < 2
        panel = grid;
    end
    panel.Parent.RowHeight{panel.Layout.Row} = sum([grid.RowHeight{:}]) + ...
        (numel(grid.RowHeight)-1) * grid.RowSpacing + sum(grid.Padding([2 4]));
end
