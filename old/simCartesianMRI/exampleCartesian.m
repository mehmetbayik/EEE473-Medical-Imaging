%% A script to show how simCartesianMRI() can be used.
% Use <Ctrl> + <Enter> to execute only one code cell at a time.
% A code cell is everything between two lines that start with %%:
%
%   %% I am the beginning of a code cell
%
%      < Code >
%
%   %% The next code cell starts here.
%
% Change the motion model manually in getMotion.m!
%
% See Also
%    simCartesianMRI
%    getMotion
%    getReorderLinesCartesian
error( 'exampleCartesian:CmdLine', 'Do not run the script from the command prompt!\nInstead, open exampleCartesian.m and execute the code cells step-by-step.' );

%% 2D, no motion, one acquisition:
Nread = 256;            % # read points
Ny    = 512;            % # phase enc. lines in y-direction
TR    = 10e-3;          % rep. time == time between samplings

[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny] );



%% 2D, sinosoidal motion, one acquisition:
Nread = 512;
Ny    = 512;
TR    =   5.1e-3;
ampl  =  15;            % amplitude in Px
freq  =   2.5;          % frequency in Hz

[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny], 'sinXampl', ampl, 'sinXfreq', freq );

% show all PSFs and k-spaces:
% figure, imagesc(       PSF(:,:)  ), axis image, colormap(gray(256))
% figure, imagesc(   abs(ksp(:,:)) ), axis image, colormap(gray(256))
% figure, imagesc( angle(ksp(:,:)) ), axis image, colormap(gray(256))


%% 2D, five acquisitions:
Nread = 512;
Ny    = 512;
Nacq  =   5;            % more averages!
TR    =   5.1e-3;
ampl  =  15;
freq  =   2.5;
mask  = true( Nacq * Ny, 1);    % define a mask of sampling bins
                                % We use more bins than No. of matrix lines,
                                % resulting in averaging

[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny], 'mask', mask, 'sinXampl', ampl, 'sinXfreq', freq );



%% 2D, skip every 3rd line:
Nread = 512;
Ny    = 512;
Nacq  =   1;
TR    =   5.1e-3;
ampl  =  15;
freq  =   2.4;
mask  = true( Nacq * Ny, 1);
mask(3:3:end) = false;          % ignore every 3rd line

[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny], 'mask', mask, 'sinXampl', ampl, 'sinXfreq', freq );



%% 2D, skip a block of successive lines:
Nread = 512;
Ny    = 512;
Nacq  =   1;
TR    =   5.1e-3;
ampl  =  15;
freq  =   2.4;
mask  = true( Nacq * Ny, 1);
mask(100:240) = false;          % ignore a block of lines

[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny], 'mask', mask, 'sinXampl', ampl, 'sinXfreq', freq );



%% 3D, one acquisition
Nread = 512;
Ny    = 512;
Nz    =  64;
TR    =   5.1e-3;
ampl  =  15;
freq  =   2.5;

clear PSF ksp
[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny Nz], 'sinXampl', ampl, 'sinXfreq', freq   );


%% 3D, three acquisitions
Nread = 512;
Ny    = 512;
Nz    =  64;
Nacq  =   3;        % more averages
TR    =   5.1e-3;
mask  = true( Nacq * Ny*Nz, 1);
ampl  =  15;
freq  =   2.5;

clear PSF ksp
[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny Nz], 'sinXampl', ampl, 'sinXfreq', freq, 'mask', mask );


%% 3D, Let the point move on an oblique ellipsis
Nread = 256;
Ny    = 256;
Nz    =  64;
Nacq  =   6;
TR    =   5.1e-3;
cosXampl = 25;
sinYampl = 53;
sinZampl =  8;
freq     =  4;
mask  = true( Nacq * Ny*Nz, 1);

clear PSF ksp
[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny Nz], 'cosXampl', cosXampl,  ...
                                                                 'sinYampl', sinYampl,  ...
                                                                 'sinZampl', sinZampl,  ...
                                                                 'cosXfreq', freq,      ...
                                                                 'sinYfreq', freq,      ...
                                                                 'sinZfreq', freq,      ...
                                                                 'mask', mask       ...
                                                                 );

%% 3D, turn respiration an heart beat on
Nread = 256;
Ny    = 256;
Nz    =  64;
Nacq  =   2;
TR    =   5.1e-3;
respAmpl   = 20;
respirFreq =  0.1;
heartXampl =  8;
heartYampl =  1;
heartFreq  = 85/60;
mask  = true( Nacq * Ny * Nz, 1);

[PSF, ksp] = simCartesianMRI( 'TR', TR, 'matrix', [Nread Ny Nz], 'respiYampl', respAmpl,   ...
                                                                 'respirFreq', respirFreq, ...
                                                                 'heartXampl', heartXampl, ...
                                                                 'heartYampl', heartYampl, ...
                                                                 'heartFreq', heartFreq, ...
                                                                 'mask', mask );
