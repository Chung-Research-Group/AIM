function stale = aim_result_state(ui, lastRun, inputs)
%AIM_RESULT_STATE Keep a warning visible even when the status line changes.
    stale = nargin>1 && ~isempty(lastRun) && ~isequaln(lastRun,inputs);
    ui.Stale.Visible = stale;
    ui.Folder.Visible = ~stale;
end
