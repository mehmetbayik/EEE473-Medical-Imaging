%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%% Simulate Motion Artifacts in MRI K-Space Data %%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; close all;

% Load txt (PATH: splitData{1,1}, IMAGE_ID: splitData{1,2})
lines = readlines('t1w_files.txt');
splitData = split(lines, ','); 

start_id = 1;
end_id = 92; 
% 1. Load K-Space Data

for i = start_id:end_id

    filename = splitData{i,1};
    imageid = splitData{i,2};
    disp([int2str(i),'. Image is processing with filename: ', filename, ' and with ID: ', imageid]);
    img = niftiread(filename);
    data = double(img);
    %disp(['Image shape: ', mat2str(size(data))]);

    kspace = fftn(data);
    kspace = fftshift(kspace);
    ks = kspace;

    % 2. Define Slice Range to Process
    [yres, xres, zres] = size(ks);
    num_slices_to_process = 31;  % Adjust as needed
    %mid_slice = round(zres / 2);
    mid_slice = 172;
    display_slice = mid_slice;  % Slice to display in the results
    start_slice = max(1, mid_slice - floor(num_slices_to_process / 2));
    end_slice = min(zres, mid_slice + ceil(num_slices_to_process / 2) - 1);
    slice_ids = start_slice:end_slice;

    %fprintf('Processing slices %d to %d out of %d total slices.\n', start_slice, end_slice, zres);
    % Start Time
    tic

    % 3. Extract Subset of K-Space
    ks_subset = ks(:, :, slice_ids);

    % 4. Define Trajectory Parameters
    % trajec: Matrix indicating which motion parameters to apply to each line
    % currently, we apply the same motion to all lines
    trajec_subset = ones(yres, num_slices_to_process);  % [yres x zres_subset]

    % 4. Define Motion Parameters
    %transy: Translation along the Y-axis (voxel units).
    %transx: Translation along the X-axis (voxel units).
    %transz: Translation along the Z-axis (voxel units).
    %yaw: Rotation around the Y-axis (degrees).
    %pitch: Rotation around the X-axis (degrees).
    %roll: Rotation around the Z-axis (degrees).
    transy = randi([50,150], 1, 1);
    transx = randi([50,200], 1, 1);
    transz = randi([50,200], 1, 1);
    motion_subset = [transy, transx, transz, 0, 0, 0];  % [transy, transx, transz, yaw, pitch, roll]

    % 5. Apply motion_simul to Subset
    output_ks_subset = motion_simul(ks_subset, trajec_subset, motion_subset);

    % 6. Replace Processed Subset Back into Full K-Space
    ks_modified = ks;
    ks_modified(:, :, slice_ids) = output_ks_subset;

    % 7. Reconstruct Image from Modified K-Space
    img_modified = ifftn(ifftshift(ks_modified));
    img_original = ifftn(ifftshift(ks));

        
    %{
     % 8. Visualize the Results
    figure;
    subplot(1,2,1);
    imshow(img_original(:, :, display_slice), []);


    axis off; colormap gray;
    title('Original Image');

    subplot(1,2,2);
    %imshow(abs(img_modified(:, :, display_slice)), []);
    % Take real parts
    imshow(real(img_modified(:, :, display_slice)), []);

    axis off; colormap gray;
    title('Motion-Affected Image');

    % Save Plot
    saveas(gcf, 'demo_motion_results.png');

    % 9. Save or Export Results
    % Save the modified k-space and images if needed
    % save('demo_kspace_motion.mat', 'ks_modified'); 
    %}

    % 10. Save Images as PNG

    % Original Image
    % Normalize the image data to [0, 1]
    img_to_save = real(img_original(:, :, display_slice));
    img_norm = img_to_save - min(img_to_save(:));
    img_norm = img_norm / max(img_norm(:));
    img_uint8 = uint8(255 * img_norm);
    imwrite(img_uint8, ['dataset/',imageid,'_original','.png']);

    % Modified Image
    % Normalize the image data to [0, 1]
    img_to_save_m = real(img_modified(:, :, display_slice));
    img_norm_m = img_to_save_m - min(img_to_save_m(:));
    img_norm_m = img_norm_m / max(img_norm_m(:));
    img_uint8_m = uint8(255 * img_norm_m);
    % Save as PNG
    imwrite(img_uint8_m, ['dataset/',imageid,'_motion','.png']);

    % End Time
    toc;
    t2 = toc * (end_id - i)/60;
    fprintf('Remaining images: %d\n', end_id - i);
    fprintf('Remaining time: %d\n', t2);

end