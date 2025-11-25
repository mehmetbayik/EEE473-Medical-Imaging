%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Example: Using motion_simul on the k-space loaded from Python
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% 1) Load k-space from .mat
load('kspace.mat', 'kspace');  % 'kspace' is now in your MATLAB workspace
ks = kspace;  % optionally rename for clarity

[yres, xres, zres] = size(ks);

% 2) Define a trajectory (trajec) for each line in y & each slice in z
%    Must be [yres x zres] in size. For a simple example (same motion state):
trajec = ones(yres, zres);

% 3) Define or load your motion parameters
%    motion is [max(trajec(:)) x 6], i.e. [1 x 6] if trajec is all 1’s.
%    The columns are [transY, transX, transZ, yaw, pitch, roll].
%    For instance:
motion = [2, 0, 0, 3, 0, 5]; 
% => 2-voxel shift in Y, 0 in X & Z, 3° yaw, 0° pitch, 5° roll

% 4) Apply motion_simul
%    Make sure motion_simul.m is on your MATLAB path
out_ks = motion_simul(ks, trajec, motion);

% 5) Reconstruct motion-affected image
%    If you used fftshift in Python, do an ifftshift here before ifftn:
out_kspace_centered = ifftshift(out_ks);
motion_affected_img = ifftn(out_kspace_centered);

% (Alternatively, if your motion_simul already re-centered data,
%  you can skip the shift step accordingly.)

% 6) View slices
slice_id = round(zres/2);
figure;
subplot(1,2,1);
temp = ifftn(ifftshift(ks));
temp = abs(temp);
imshow(temp(:,:,slice_id));
axis off; colormap gray; title('Original');
subplot(1,2,2);
imshow(abs(motion_affected_img(:,:,slice_id)));
axis off; colormap gray; title('Motion-Affected');
