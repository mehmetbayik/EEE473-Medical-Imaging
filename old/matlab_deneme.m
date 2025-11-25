% This is a matlab code

% Some basic operations
a = 5;
b = 3;
c = a + b;
disp(c);

%{
 
% show the middle slice of sonuc.mat

%{
img = nib.load('ds004173-1.0.2.nosync/sub-000103/anat/sub-000103_acq-standard_T1w.nii.gz')
data = img.get_fdata()  # This is a 3D NumPy array: shape = (nx, ny, nz)
print("Image shape:", data.shape) 
kspace = np.fft.fftn(data, axes=(0,1,2))  
kspace = np.fft.fftshift(kspace)  
 
%}
filename = 'ds004173-1.0.2.nosync/sub-000103/anat/sub-000103_acq-standard_T1w.nii.gz';
img = niftiread(filename);
data = double(img);
disp(['Image shape: ', mat2str(size(data))]);

% Show the middle slice of the image
figure;
imshow(img(:,:,round(end/2)), []);


kspace = fftn(img);
kspace = fftshift(kspace);

% Visualize the magnitude of the central slice in k-space
% centralSlice = abs(kspace(:,:,round(end/2)));
% figure;
% imagesc(log(1 + centralSlice)); % Log scaling for better visibility
% colormap(gray);
% colorbar;
% title('Central Slice of k-space Magnitude');
% xlabel('Frequency X');
% ylabel('Frequency Y');

% Visualize image
image = ifftn(ifftshift(kspace));
figure;
imshow(image(:,:,round(end/2)), []); 
%}


%{
 % Read all lines from the file
lines = readlines('t1w_files.txt');
% Split each line by comma as PATH, IMAGE_ID
splitData = split(lines, ','); 
% PATH: splitData{1,1}, IMAGE_ID: splitData{1,2}
disp(splitData{1,1});
disp(splitData{1,2});
 
%}

tr = 0.006;
scantime= 0.06*192*20;
amp = 3;
hz = 0.07*tr*6;

t = double((1:scantime)).' .* (tr/1000);
res = amp*sin(2*pi*hz*t);
disp(res);