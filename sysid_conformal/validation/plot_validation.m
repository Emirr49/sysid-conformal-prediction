function plot_validation(S, sysR, inR, noiseR, splitR, save_dir)
%PLOT_VALIDATION  One window, four tabs. Click a legend entry to hide a line.
%   Optional save_dir: exports each tab as a PNG into that folder.

fig = figure(Name="SysID validation", Position=[50 50 1300 780]);
tg  = uitabgroup(fig);

t1 = uitab(tg, Title="1. Input / Output");
t2 = uitab(tg, Title="2. System & input");
t3 = uitab(tg, Title="3. Splits");
t4 = uitab(tg, Title="4. PSD perm test");

plot_tab_data(t1, S, noiseR);
plot_tab_system(t2, S, sysR, inR);
plot_tab_splits(t3, S, noiseR, splitR);
plot_tab_perm(t4, splitR);
make_legends_clickable(fig);

if nargin >= 6 && strlength(save_dir) > 0
    if ~exist(save_dir, "dir"), mkdir(save_dir); end
    tabs  = [t1 t2 t3 t4];
    files = ["1_input_output_splits.png", "2_system_input.png", ...
             "3_split_spec.png", "4_psd_perm_test.png"];
    for k = 1:numel(tabs)
        tg.SelectedTab = tabs(k); drawnow;
        exportgraphics(tabs(k), fullfile(save_dir, files(k)), Resolution=150);
    end
    tg.SelectedTab = t1;
end
end
