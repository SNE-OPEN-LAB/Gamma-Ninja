-- Gamma-Ninja: clickable start for the analysis window (macOS).
--
-- This app does no analysis itself: it only calls gui/launch_gamma.sh in
-- the project folder. Engine and window program stay plain editable files,
-- so a changed line takes effect immediately and an error is easy to fix.
-- Start and errors are written to gui/app.log.
--
-- The app looks for the project folder in this order:
--   1. directly next to this app (that is the case in the Gamma-Ninja folder)
--   2. the folder remembered from an earlier question
--   3. a question: choose the folder yourself (it is then remembered)

on bundlePath()
	return do shell script "printf %s " & quoted form of (POSIX path of (path to me)) & " | sed 's|/$||'"
end bundlePath

on logLine(msg, logFile)
	if logFile is "" then return
	try
		do shell script "echo " & quoted form of msg & " >> " & quoted form of logFile
	end try
end logLine

on savedFolder()
	try
		return do shell script "cat " & quoted form of ((my bundlePath()) & "/Contents/Resources/gamma_folder.txt")
	end try
	return ""
end savedFolder

on saveFolder(folderPath)
	try
		set resDir to (my bundlePath()) & "/Contents/Resources"
		do shell script "mkdir -p " & quoted form of resDir & "; printf %s " & quoted form of folderPath & " > " & quoted form of (resDir & "/gamma_folder.txt")
	end try
end saveFolder

on helperIn(folderPath)
	-- Returns the start helper if this folder holds the analysis program.
	if folderPath is "" then return ""
	try
		return do shell script "d=" & quoted form of folderPath & "; d=${d%/}; if [ -f \"$d/gui/launch_gamma.sh\" ] && [ -f \"$d/gui/hard_subtract_gui.py\" ]; then printf %s \"$d/gui/launch_gamma.sh\"; fi"
	end try
	return ""
end helperIn

on projectFolderOf(helperPath)
	return do shell script "printf %s \"$(dirname " & quoted form of helperPath & " | xargs dirname)\""
end projectFolderOf

on findHelper()
	-- 1: next to this app
	try
		set appFolder to do shell script "printf %s \"$(dirname " & quoted form of (my bundlePath()) & ")\""
		set helper to my helperIn(appFolder)
		if helper is not "" then return helper
	end try
	-- 2: folder remembered from an earlier run
	set helper to my helperIn(my savedFolder())
	if helper is not "" then return helper
	return ""
end findHelper

on run
	set helper to my findHelper()
	
	-- 3: nothing found -> ask once and remember the answer
	if helper is "" then
		try
			set chosenFolder to POSIX path of (choose folder with prompt "In welchem Ordner liegt Gamma-Ninja? (hard_subtract.py und der Ordner gui/)")
			set helper to my helperIn(chosenFolder)
			if helper is not "" then my saveFolder(chosenFolder)
		end try
	end if
	if helper is "" then
		display alert "Gamma-Ninja" message "Ich habe das Analyseprogramm nicht gefunden. Erwaehnt werden ein Ordner gui/ mit hard_subtract_gui.py und hard_subtract.py daneben." as warning
		return
	end if
	
	set logFile to do shell script "printf %s \"$(dirname " & quoted form of helper & ")/app.log\""
	my logLine("applet start, helper=" & helper, logFile)
	
	-- Short check first: sources and a Python with the picture libraries?
	try
		do shell script "sh " & quoted form of helper & " --check"
	on error errText
		my logLine("check fehlgeschlagen: " & errText, logFile)
		display alert "Gamma-Ninja" message (errText & return & return & "Projektordner: " & (my projectFolderOf(helper))) as warning
		return
	end try
	
	-- Start the window as its own process: it stays open after this starter ends.
	try
		do shell script "nohup sh " & quoted form of helper & " >/dev/null 2>&1 &"
		my logLine("window started", logFile)
	on error errText
		my logLine("start failed: " & errText, logFile)
		display alert "Gamma-Ninja" message (errText & return & return & "Details: gui/app.log") as warning
	end try
end run
