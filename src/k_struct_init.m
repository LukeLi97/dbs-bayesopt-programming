function k = k_struct_init(m, model_positive, mode_negative)
    if model_positive == 0
        try
            switch mode_negative
                case 1 % single-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 100, 'pol', 1, 'imp', 1);
                    end
                case 2 % dual-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 50, 'pol', 1, 'imp', 1); 
                    end
                case 3 % triple-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 33.33, 'pol', 1, 'imp', 1); 
                    end
                case 4 % quad-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 25, 'pol', 1, 'imp', 1); 
                    end                    
                otherwise
                    error('Invalid model value. Model must be 1, 2, or 3.');
            end
        catch ME
            % Handle the error
            fprintf('An error occurred: %s\n', ME.message);
            % Return a default structure if an error happens
            k = struct('perc', NaN, 'pol', NaN, 'imp', NaN);
        end
    else
        try
            switch mode_negative
                case 1 % single-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 100, 'pol', 1, 'imp', 1);
                    elseif m == 1
                        k = struct('perc', 100, 'pol', 2, 'imp', 1);
                    end
                case 2 % dual-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 50, 'pol', 1, 'imp', 1);
                    elseif m == 1
                        k = struct('perc', 100, 'pol', 2, 'imp', 1);
                    end
                case 3 % triple-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 33.33, 'pol', 1, 'imp', 1);
                    elseif m == 1
                        k = struct('perc', 100, 'pol', 2, 'imp', 1);
                    end
                case 4 % quad-contact mode (cathode)
                    if m == 0
                        k = struct('perc', 0, 'pol', 0, 'imp', 1); 
                    elseif m == -1
                        k = struct('perc', 25, 'pol', 1, 'imp', 1);
                    elseif m == 1
                        k = struct('perc', 100, 'pol', 2, 'imp', 1);
                    end                 
                otherwise
                    error('Invalid model value. Model must be 1, 2, or 3.');
            end
        catch ME
            % Handle the error
            fprintf('An error occurred: %s\n', ME.message);
            % Return a default structure if an error happens
            k = struct('perc', NaN, 'pol', NaN, 'imp', NaN);
        end
    end
end

% function  k = k_struct_init(m,model)
%     switch model
%         case 1 % single-contact mode
%            if m == 0
%               k = struct('perc', 0, 'pol', 0, 'imp', 0); 
%            elseif m == -1
%               k = struct('perc', 100, 'pol', 0, 'imp', 1); 
%            end
%         case 2 % dual-contact mode
%            if m == 0
%               k = struct('perc', 0, 'pol', 0, 'imp', 0); 
%            elseif m == -1
%               k = struct('perc', 50, 'pol', 0, 'imp', 1); 
%            end
%         case 3 % triple-contact mode
%            if m == 0
%               k = struct('perc', 0, 'pol', 0, 'imp', 0); 
%            elseif m == -1
%               k = struct('perc', 33.33, 'pol', 0, 'imp', 1); 
%            end
%         otherwise
%     end
% end