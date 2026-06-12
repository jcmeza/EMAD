function [prob] = getProb(iprob)
% GETPROB(iprob) Return fields corresponding to the ith test problem
%
% prob = getProb(iprob)
%
%   Input
%       iprob integer between 1 and 4
%
%   Output
%       prob Structure containing the following information: 
%           prob.name  string containing a description of the test problem
%           prob.func  function handle pointing to the function "f" that computes RHS
%           prob.BC    function handle pointing to the function evaluating the BC
%
%   Written by J.C. Meza (JCMeza@lbl.gov)   2/10/2010
%
switch iprob
    case 1,
        prob.name = 'DeanGlow1';
        prob.func = @DeanGlow1;
        prob.BC   = @DeanGlow1BC;
    case 2,
        prob.name = 'DeanGlow2';
        prob.func = @DeanGlow2;
        prob.BC   = @DeanGlow2BC;
    case 3,
        prob.name = 'DeanGlow3';
        prob.func = @DeanGlow3;
        prob.BC   = @DeanGlow3BC;
    case 4,
        prob.name = 'DeanGlow4';
        prob.func = @DeanGlow4;
        prob.BC   = @DeanGlow4BC;
    otherwise, % default case
        disp('Warning: iprob should be between 1 and 4');
        disp('Warning: setting prob to DeanGlow1');
        prob.name = 'DeanGlow1';
        prob.func = @DeanGlow1;
        prob.BC   = @DeanGlow1BC;
end

end

