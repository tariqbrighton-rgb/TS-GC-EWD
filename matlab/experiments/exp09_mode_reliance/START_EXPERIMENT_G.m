function START_EXPERIMENT_G(mode,dataset)
% Launch new G without touching original E/F data or output directories.
if nargin<1,mode='preflight';end
if nargin<2,dataset='all';end
here=fileparts(mfilename('fullpath'));addpath(here);
RUN_EXPERIMENT_G(mode,dataset);
end
