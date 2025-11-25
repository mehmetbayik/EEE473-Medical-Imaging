%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Example script: simulate MRI motion without a GUI
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% 1) Load or create 3D k-space data (ks)
% Suppose ks has size (yres x xres x zres). 
% For demonstration, we'll make random complex data:
yres = 64;
xres = 64;
zres = 32;
ks = randn(yres, xres, zres) + 1i*randn(yres, xres, zres);

%% 2) Create or load the trajectory matrix (trajec)
% trajec must be size [yres x zres], with each element pointing to 
% which row in "motion" to use. If we want the same motion for all lines:
trajec = ones(yres, zres);

%% 3) Create or load the motion parameters (motion)
% motion must be size [max(trajec(:)) x 6].
% Each row: [trans_y, trans_x, trans_z, yaw, pitch, roll]
% For example, just do a small shift in y and a 5-degree roll:
motion = [0.3, 0, 0, 0, 0, 5];  
%   => 0.3 voxel shift in Y, 0 in X and Z, roll=5 deg

%% 4) Call the motion_simul function
% (Make sure motion_simul.m is on the MATLAB path)
output_ks = motion_simul(ks, trajec, motion);

%% 5) Compare or reconstruct
% We'll do a simple 2D IFFT across y and x for each z-slice
% (assuming you have an ifft2c.m function or just use ifft2)
img_original = ifft2(ks);       % or ifft2c if you prefer centered FT
img_motion   = ifft2(output_ks);

% View one slice in the middle
midSlice = round(zres/2);

figure;
subplot(1,2,1);
imshow(abs(img_original(:,:,midSlice)), []);
title('Original');
subplot(1,2,2);
imshow(abs(img_motion(:,:,midSlice)), []);
title('Motion-Affected');

