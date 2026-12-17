% SYSID_VALIDATION  Sanity checks for the SysID + conformal experiment.
% Same data as sysid_conformal.m (both call sysid_setup.m).
% Each check lives in its own short file under validation/.
%
%   A. System - stable? sensible damping / gain?      -> check_system.m
%   B. Input  - exciting enough for a 2nd-order model? -> check_input.m
%   C. Noise  - SNR (overall + per split)              -> check_noise.m
%   D. Splits - size, effective size, same spec?       -> check_splits.m

clear; clc; close all;
addpath(fullfile(fileparts(mfilename("fullpath")), "validation"));
addpath(fullfile(fileparts(mfilename("fullpath")), "validation", "helpers"));

S = sysid_setup();

sysR   = check_system(S);
inR    = check_input(S, sysR);
noiseR = check_noise(S);
splitR = check_splits(S, sysR);

save_dir = fullfile(fileparts(mfilename("fullpath")), "figures");
plot_validation(S, sysR, inR, noiseR, splitR, save_dir);   % one window, 3 tabs + PNGs
