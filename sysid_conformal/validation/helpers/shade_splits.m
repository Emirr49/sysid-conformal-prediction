function shade_splits(S, yl)
%SHADE_SPLITS  Coloured background band + label for each split. Leaves hold on.
names  = ["Train", "Cal", "Test"];
splits = {S.idx_tr, S.idx_cal, S.idx_te};
cols   = split_colors();
hold on
for k = 1:3
    x0 = S.t(splits{k}(1));  x1 = S.t(splits{k}(end));
    patch([x0 x1 x1 x0], yl([1 1 2 2]), cols(k,:), FaceAlpha=0.12, ...
        EdgeColor="none", HandleVisibility="off");
    text((x0+x1)/2, yl(2), names(k), HorizontalAlignment="center", ...
        VerticalAlignment="top", FontWeight="bold", Color=cols(k,:));
end
end
