function make_legends_clickable(fig)
%MAKE_LEGENDS_CLICKABLE  Click a legend entry to hide/show its line.
for L = findobj(fig, "Type", "legend")'
    L.ItemHitFcn = @(~, evt) toggle(evt.Peer);
end
end

function toggle(h)
if h.Visible == "on", h.Visible = "off"; else, h.Visible = "on"; end
end
