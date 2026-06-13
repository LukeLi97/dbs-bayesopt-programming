% function appendLog(hEdit, msg)
%     if isgraphics(hEdit)
%         oldText = get(hEdit, 'String');
%         if ischar(oldText)
%             oldText = {oldText};
%         end
%         newText = [oldText; {msg}];
%         set(hEdit, 'String', newText);
%         drawnow;
%     end
% end

function appendLog(hEdit, msg)
    if isgraphics(hEdit)
        oldText = get(hEdit, 'String');
        if ischar(oldText)
            oldText = {oldText};
        end
        newText = [oldText; {msg}];
        set(hEdit, 'String', newText);

        % hard-coded font settings
        set(hEdit, 'FontName', 'Microsoft YaHei');% Microsoft YaHei, Consolas
        set(hEdit, 'FontSize', 10);

        drawnow;
    end
end

