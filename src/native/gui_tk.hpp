#pragma once
#include <cerrno>
#include <poll.h>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <sys/wait.h>
#include <unistd.h>

namespace gui {
// One local Tk window, no temporary scripts, network service or shell.
// Only hex-encoded UTF-8 crosses the boundary as data, including file names.
constexpr char tkProgram[]=R"TK(
if {![llength [info commands wm]]} {exit 1}
wm title . BridgePRS-2
wm geometry . +45+12
wm minsize . 630 400
set ink #153849
set accent #00796b
font create MainFont {*}[font actual TkDefaultFont] -size 11
font create BoldFont {*}[font actual MainFont] -weight bold
font create Section {*}[font actual BoldFont] -slant italic
font create Heading {*}[font actual MainFont] -weight bold -size 16
ttk::style configure TLabel -font MainFont
ttk::style configure TButton -font MainFont -padding {8 3}
ttk::style configure TEntry -padding {5 2}
ttk::style configure TCombobox -padding {5 2}
ttk::style configure Workflow.TRadiobutton -font BoldFont -foreground $ink
frame .banner -background $ink
canvas .banner.logo -width 100 -height 48 -background $ink -highlightthickness 0
pack .banner.logo -side left -padx {18 10} -pady 5
foreach x {26 74} {
  .banner.logo create line $x 7 $x 38 -fill white -width 3
}
.banner.logo create line 2 29 26 10 50 32 74 10 98 29 -smooth true -splinesteps 20 -fill white -width 2
.banner.logo create line 1 29 99 29 -fill white -width 2
.banner.logo create line 2 40 18 37 34 40 50 37 66 40 82 37 98 40 -smooth true -fill #63dcca -width 2
label .banner.name -text BridgePRS-2 -foreground white -background $ink -font Heading
pack .banner.name -side left
pack .banner -fill x
proc decode {v} {return [encoding convertfrom utf-8 [binary format H* $v]]}
proc nextOutput {dir} {
  for {set n 1} {1} {incr n} {
    if {[catch {file lstat [file join $dir output-$n] info}]} {return output-$n}
  }
}
proc suggestOutput {} {
  global value suggested
  if {[info exists suggested] && $value(2) eq $suggested && [file isdirectory $value(1)]} {
    set suggested [nextOutput $value(1)]
    set value(2) $suggested
  }
}
proc browse {i kind label} {
  global value
  set base [file dirname $value($i)]
  if {$kind==2 && [file isdirectory $value($i)]} {set base $value($i)}
  if {![file isdirectory $base]} {set base [pwd]}
  if {$kind==15} {
    set result [tk_getSaveFile -parent . -title $label -initialdir $base -initialfile [file tail $value($i)] -defaultextension .config -confirmoverwrite 0]
  } elseif {$kind==2} {
    set result [tk_chooseDirectory -parent . -title $label -initialdir $base -mustexist 1]
  } else {
    set result [tk_getOpenFile -parent . -title $label -initialdir $base]
  }
  if {$result ne ""} {
    set value($i) $result
    if {$i==1 && $kind==2} {suggestOutput}
    .body.w$i xview end
    if {$kind in {7 12}} {sendPage 4}
  }
}
# C++ quotes the command, so the live preview and command.txt use the same paths.
proc requestPreview {n args} {
  global value busy
  if {$busy} return
  puts stdout preview
  for {set i 0} {$i<$n} {incr i} {
    binary scan [encoding convertto utf-8 $value($i)] H* encoded
    puts stdout $encoded
  }
  flush stdout
}
proc scrollPreview {widget args} {
  # Ignore a queued scrollbar event after the preview that owns it is gone.
  if {[info exists ::commandBox] && $widget eq $::commandBox && [winfo exists $widget]} {
    $widget yview {*}$args
  }
}
proc setPreview {n encoded} {
  global value busy commandBox
  if {$busy || ![info exists commandBox]} return
  set value($n) [decode $encoded]
  set w $commandBox
  $w configure -state normal
  $w delete 1.0 end
  $w insert end $value($n)
  $w configure -state disabled
}
proc sendPage {action} {
  global value busy
  if {$busy} return
  set busy 1
  puts stdout $action
  for {set i 0} {$i<[array size value]} {incr i} {
    binary scan [encoding convertto utf-8 $value($i)] H* encoded
    puts stdout $encoded
  }
  flush stdout
}
proc matchLD {args} {
  global value ldNames
  set name [string trim $value(0)]
  set matches [lsearch -all -inline -exact -nocase $ldNames $name]
  set value(2) ""
  if {$name in $ldNames} {
    set value(2) $name
  } elseif {[llength $matches]==1} {
    set value(2) [lindex $matches 0]
  }
}
proc requestLD {args} {
  global value busy ldNames
  if {$busy} return
  set ldNames {}
  set value(2) ""
  .body.w2 configure -values {} -state disabled
  .body.ldStatus configure -text "Checking folder..."
  binary scan [encoding convertto utf-8 $value(1)] H* encoded
  puts stdout ldquery
  puts stdout $encoded
  flush stdout
}
proc showLD {folder status choices} {
  global value busy ldNames
  if {$busy || [decode $folder] ne $value(1)} return
  set ldNames [lmap item $choices {decode $item}]
  .body.w2 configure -values $ldNames -state [expr {[llength $ldNames]?"readonly":"disabled"}]
  .body.ldStatus configure -text [decode $status] -foreground [expr {[llength $ldNames]?$::accent:"#ae2721"}]
  matchLD
}
proc markRequired {i label args} {
  global value ink
  if {$value($i) eq ""} {
    $label configure -foreground #ae2721
  } else {
    $label configure -foreground $ink
  }
}
proc hideTip {} {
  if {[info exists ::tipAfter]} {after cancel $::tipAfter; unset ::tipAfter}
  if {[winfo exists .hint]} {destroy .hint}
}
proc showTip {w text} {
  if {![winfo exists $w]} return
  hideTip
  toplevel .hint
  wm overrideredirect .hint 1
  label .hint.text -text $text -justify left -wraplength 405 -padx 8 -pady 6 -foreground $::ink -background #e6f5f1 -relief solid -borderwidth 1
  pack .hint.text
  update idletasks
  set x [expr {max(0,min([winfo pointerx .]+10,[winfo screenwidth .]-[winfo reqwidth .hint]-8))}]
  set y [expr {[winfo pointery .]+21}]
  if {$y+[winfo reqheight .hint]>[winfo screenheight .]} {set y [expr {[winfo pointery .]-[winfo reqheight .hint]-8}]}
  wm geometry .hint +$x+$y
  raise .hint
}
proc attachTip {w tip} {
  if {$tip eq ""} return
  bind $w <Enter> [list scheduleTip $w [decode $tip]]
  foreach key {<Leave> <ButtonPress> <KeyPress> <FocusOut>} {bind $w $key hideTip}
}
proc scheduleTip {w text} {
  hideTip
  set ::tipAfter [after 450 [list showTip $w $text]]
}
proc render {title tip next extra back error rows removeBase} {
  global value ink accent busy suggested commandBox
  set busy 1
  hideTip
  unset -nocomplain commandBox
  foreach w {.body .footer} {if {[winfo exists $w]} {destroy $w}}
  unset -nocomplain value
  unset -nocomplain suggested
  set busy 0
  ttk::frame .body -padding {24 15 24 12}
  pack .body -fill both -expand yes
  grid columnconfigure .body 1 -weight 1
  ttk::label .body.title -text [decode $title] -font Heading -foreground $ink
  grid .body.title -row 0 -column 0 -columnspan 3 -sticky w
  if {$tip ne ""} {
    ttk::label .body.tip -text [decode $tip] -wraplength 650 -justify left -foreground #425968
    grid .body.tip -row 1 -column 0 -columnspan 3 -sticky ew -pady {5 10}
  } else {grid configure .body.title -pady {0 10}}
  # Do not change wrap length in response to a geometry change.
  set i 0
  set firstFocus .body.w0
  set col 0
  foreach row $rows {
    lassign $row kind name data options tooltip
    set label [decode $name]
    set value($i) [decode $data]
    set w .body.w$i
    set r [expr {2*$i+3}]
    set group ""
    if {$label eq "Name"} {set group Population}
    if {$label eq "Outcome"} {set group "GWAS Data"}
    if {$kind==4} {set group "Command"}
    if {$kind==9 && !$col} {set group "Column names"}
    if {$label eq "Common SNP list"} {set group "Optional inputs"}
    if {$label eq "Genotype layout" && $i==3} {set group "Target scoring"}
    if {$group ne ""} {
      ttk::label .body.section$i -text $group -font Section -foreground $accent
      grid .body.section$i -row [expr {$r-1}] -column 0 -sticky w -pady {5 1}
      ttk::separator .body.line$i -orient horizontal
      grid .body.line$i -row [expr {$r-1}] -column 1 -columnspan 2 -sticky ew
    }
    if {$kind==5} {
      ttk::frame $w
      grid $w -row $r -column 0 -columnspan 3 -sticky ew -pady {0 14}
      set j 0
      foreach {title inputs} $options {
        set name [decode $title]
        incr j
        ttk::radiobutton $w.r$j -style Workflow.TRadiobutton -text "$j. $name" -variable value($i) -value $name
        ttk::label $w.d$j -text [decode $inputs] -foreground #425968
        bind $w.d$j <Button-1> [list $w.r$j invoke]
        grid $w.r$j -row $j -column 0 -sticky w -pady 7
        grid $w.d$j -row $j -column 1 -sticky w -padx {20 0}
        if {$name eq $value($i)} {set firstFocus $w.r$j}
      }
    } elseif {$label in {{Effect scale} {Discovery cases} {Discovery controls}}} {
      if {$label eq "Effect scale"} {
        ttk::frame .body.binary
        grid .body.binary -row $r -column 0 -columnspan 3 -sticky ew -pady {2 3}
        set k 0
      }
      set box .body.binary.w$i
      ttk::label .body.binary.l$i -text $label
      if {$kind==3} {
        ttk::combobox $box -state readonly -font MainFont -width 17 -textvariable value($i) -values [lmap v $options {decode $v}]
      } else {
        ttk::entry $box -font MainFont -width 12 -textvariable value($i)
      }
      attachTip $box $tooltip
      grid columnconfigure .body.binary $k -weight 1
      grid .body.binary.l$i -row 0 -column $k -sticky w -padx 2
      grid $box -row 1 -column $k -sticky ew -padx 2
      incr k
    } elseif {$kind in {13 14}} {
      ttk::checkbutton $w -text $label -variable value($i) -onvalue Yes -offvalue No
      if {$kind==14} {$w state disabled}
      grid $w -row $r -column 0 -columnspan 3 -sticky w -pady {5 0}
      attachTip $w $tooltip
    } elseif {$kind==10} {
      set tone [expr {[string match "Found 22 *" $value($i)] || [string match "One set*" $value($i)] || [string match "Choose *" $value($i)] || [string match "1 genome*" $value($i)] ? $accent : "#ae2721"}]
      ttk::label $w -text $value($i) -foreground $tone -font BoldFont -wraplength 535
      grid $w -row $r -column 1 -columnspan 2 -sticky w
    } elseif {$kind==9} {
      if {!$col} {
        ttk::frame .body.headers
        grid .body.headers -row $r -column 0 -columnspan 3 -sticky ew -pady {3 6}
      }
      set box .body.headers.w$i
      set caption .body.headers.l$i
      ttk::label $caption -text $label
      set choices {}
      foreach item $options {lappend choices [decode $item]}
      ttk::combobox $box -state readonly -font MainFont -width 8 -textvariable value($i) -values $choices
      grid columnconfigure .body.headers $col -weight 1 -uniform fields
      grid $caption -row 0 -column $col -padx 2 -sticky w
      grid $box -row 1 -column $col -padx 2 -sticky ew
      markRequired $i $caption
      trace add variable value($i) write [list markRequired $i $caption]
      incr col
    } elseif {$kind==4} {
      # Never reuse the name of a previous text widget for an entry or combo box.
      set w .body.command[incr ::previewNumber]
      set commandBox $w
      text $w -font TkFixedFont -wrap char -width 80 -height 15 -padx 8 -pady 6 -yscrollcommand {.body.scroll set}
      ttk::scrollbar .body.scroll -orient vertical -command [list scrollPreview $w]
      $w insert end $value($i)
      $w configure -state disabled
      grid $w -row $r -column 0 -columnspan 2 -sticky nsew
      grid .body.scroll -row $r -column 2 -sticky ns
      grid rowconfigure .body $r -weight 1
      for {set j 0} {$j<$i} {incr j} {
        trace add variable value($j) write [list requestPreview $i]
      }
    } else {
      ttk::label .body.l$i -text $label -foreground $ink
      grid .body.l$i -row $r -column 0 -sticky w -padx {0 14}
      if {$kind==16} {
        set ::ldNames [lmap item $options {decode $item}]
        set state [expr {[llength $::ldNames]?"readonly":"disabled"}]
        ttk::combobox $w -state $state -font MainFont -width 12 -textvariable value($i) -values $::ldNames
        set status [expr {[llength $::ldNames]?"Found [join $::ldNames {, }]":"No *_IDs.txt files found"}]
        if {[string length $status]>48} {set status "Found [llength $::ldNames] LD populations"}
        set color [expr {[llength $::ldNames]?$accent:"#ae2721"}]
        ttk::label .body.ldStatus -text $status -foreground $color -wraplength 340
        grid .body.ldStatus -row $r -column 1 -columnspan 2 -sticky w -padx {170 0}
        trace add variable value(0) write matchLD
        trace add variable value(1) write requestLD
      } elseif {$kind==3 || $kind==8} {
        set choices {}
        foreach item $options {lappend choices [decode $item]}
        ttk::combobox $w -state readonly -font MainFont -textvariable value($i) -values $choices
        if {$kind==8} {bind $w <<ComboboxSelected>> {sendPage 4}}
      } elseif {$kind==6} {
        ttk::entry $w -state disabled -font MainFont -textvariable value($i) -width 27
      } else {
        ttk::entry $w -font MainFont -textvariable value($i) -width 27
      }
      grid $w -row $r -column 1 -sticky ew -pady 1
      attachTip $w $tooltip
      attachTip .body.l$i $tooltip
      if {$kind==16} {
        markRequired $i .body.l$i
        trace add variable value($i) write [list markRequired $i .body.l$i]
      }
      if {$kind==11} {
        markRequired $i .body.l$i
        trace add variable value($i) write [list markRequired $i .body.l$i]
      }
      if {$kind in {1 2 7 12 15}} {
        if {$kind==15} {$w xview end}
        if {$kind in {7 12}} {
          bind $w <Return> {sendPage 4}
          $w xview end
          set label [decode $tooltip]
        }
        ttk::button .body.b$i -text Browse... -command [list browse $i $kind $label]
        grid .body.b$i -row $r -column 2 -sticky ew -padx {8 0}
      } elseif {$kind==16} {grid configure $w -sticky w} else {grid configure $w -columnspan 2}
    }
    incr i
  }
  if {[lindex $rows 0 0]==5} {
    set suggested [nextOutput $value(1)]
    bind .body.w1 <FocusOut> suggestOutput
  }
  ttk::frame .footer -padding {24 6 24 16}
  pack .footer -before .body -side bottom -fill x
  if {$back} {
    ttk::button .footer.back -text Back -command {sendPage 2}
    pack .footer.back -side left -padx 8
  }
  if {$removeBase ne ""} {
    ttk::button .footer.remove -text [decode $removeBase] -command {sendPage 5}
    pack .footer.remove -side left -padx 4
  }
  ttk::button .footer.next -text [decode $next] -default active -command {sendPage 1}
  pack .footer.next -side right
  if {$extra ne ""} {
    ttk::button .footer.extra -text [decode $extra] -command {sendPage 3}
    pack .footer.extra -side right -padx 8
  }
  wm deiconify .
  update idletasks
  raise .
  focus $firstFocus
  puts stdout shown
  flush stdout
  if {$error ne ""} {tk_messageBox -parent . -title BridgePRS-2 -icon warning -message [decode $error]}
}
wm protocol . WM_DELETE_WINDOW {sendPage 0}
bind . <Escape> {sendPage 0}
puts stdout ready
flush stdout
)TK";

inline string hex(const string& text) {
    static const char digits[]="0123456789abcdef";
    string out="{";
    for(unsigned char c:text){out+=digits[c/16];out+=digits[c%16];}
    return out+"}";
}
inline string unhex(const string& s) {
    if(s.size()%2 || s.find_first_not_of("0123456789abcdef")!=string::npos)
        throw std::runtime_error("Unexpected response from Tk.");
    string out;
    for(size_t i=0;i<s.size();i+=2)out+=char(std::stoi(s.substr(i,2),nullptr,16));
    return out;
}
struct Window {
    pid_t pid=-1;
    int input=-1,output=-1;
    using Handler=void(*)(int);
    Handler previous=SIG_DFL;
    void send(const string& s) {
        size_t off=0;
        while(off<s.size()) {
            auto n=write(input,s.data()+off,s.size()-off);
            if(n<0 && errno==EINTR)continue;
            if(n<=0)throw std::runtime_error("Cannot open the window. Use a desktop terminal with Tk (wish).");
            off+=size_t(n);
        }
    }
    string receive(bool startup=false) {
        using Clock=std::chrono::steady_clock;
        const auto limit=Clock::now()+std::chrono::seconds(12);
        string s;char c;
        for(;;) {
            if(startup) {
                auto left=std::chrono::duration_cast<std::chrono::milliseconds>(limit-Clock::now()).count();
                pollfd f{output,POLLIN,0};
                int ok=left>0 ? poll(&f,1,int(left)) : 0;
                if(ok<0 && errno==EINTR) continue;
                if(ok<=0)throw std::runtime_error("Tk did not open a window within 12 seconds. Check the desktop display and try running wish in this terminal.");
            }
            auto n=read(output,&c,1);
            if(n<0 && errno==EINTR)continue;
            if(n!=1 || s.size()>65536)throw std::runtime_error("Window closed or display unavailable. Run gui from a desktop with Tk (wish).");
            if(c=='\n')return s;
            s+=c;
        }
    }
    Window() {
        int a[2],b[2];
        if(pipe(a)<0)throw std::runtime_error("Cannot create the window input pipe.");
        if(pipe(b)<0){close(a[0]);close(a[1]);throw std::runtime_error("Cannot create the window output pipe.");}
        pid=fork();
        if(pid==0) {
            if(dup2(a[0],0)<0||dup2(b[1],1)<0)_exit(1);
            for(auto fd:{a[0],a[1],b[0],b[1]})if(fd>2)close(fd);
            execlp("wish","wish","-name","BridgePRS-2",static_cast<char*>(nullptr));
            std::perror("The optional GUI needs Tk (wish)");_exit(1);
        }
        close(a[0]);close(b[1]);input=a[1];output=b[0];
        if(pid<0){close(input);close(output);throw std::runtime_error("Cannot start Tk.");}
        previous=std::signal(SIGPIPE,SIG_IGN);
        try {
            std::cerr<<"Opening BridgePRS-2 with Tk (wish)..."<<std::endl;
            send("if {![llength [info commands wm]]} {exit 1}\nputs stdout connected\nflush stdout\n");
            require(receive(true)=="connected","Cannot connect Tk to the desktop.");
            send(tkProgram);
            require(receive(true)=="ready","Cannot initialize Tk.");
        } catch(...) {finish();throw;}
    }
    void finish() {
        if(input>=0){try{send("exit\n");}catch(...){}}
        close(input);close(output);
        int status;
        for(int i=0;i<=40;++i){
            int rc=waitpid(pid,&status,WNOHANG);
            if(rc==pid || (rc<0 && errno!=EINTR))break;
            if(i==20)kill(pid,SIGTERM);
            if(i==40){kill(pid,SIGKILL);while(waitpid(pid,&status,0)<0 && errno==EINTR){}break;}
            usleep(10000);
        }
        std::signal(SIGPIPE,previous);
    }
    ~Window(){finish();}
    Action show(Page& p) {
        std::ostringstream msg;
        msg<<"if {[catch {render "<<hex(p.title)<<" "<<hex(p.tip)<<" "<<hex(p.next)<<" "
           <<hex(p.extra)<<" "<<p.back<<" "<<hex(p.error)<<" {";
        for(auto& f:p.fields) {
            msg<<"{"<<f.kind<<" "<<hex(f.name)<<" "<<hex(f.value)<<" {";
            for(auto& v:f.options) {
                msg<<hex(v)<<" ";
                if(f.kind==Workflows)msg<<hex(workflowInputs.at(v))<<" ";
            }
            msg<<"} "<<hex(f.tooltip)<<"} ";
        }
        msg<<"} "<<hex(p.removeBase)<<"} err]} {puts stderr $err; exit 1}\n";
        send(msg.str());
        require(receive(true)=="shown","Could not display the Tk page.");
        std::cerr<<"Window open. Waiting for selection in "<<p.title<<"."<<std::endl;
        auto line=receive();
        while(line=="ldquery" && p.fields.size()>2 && p.fields[2].kind==LDChoice) {
            auto folder=unhex(receive());
            auto options=ld_panel::discover(clean(folder));
            string reply="showLD "+hex(folder)+" "+hex(ld_panel::summary(options))+" {";
            for(auto& label:options)reply+=hex(label)+" ";
            send(reply+"}\n");
            line=receive();
        }
        while(line=="preview"&&p.commandPreview) {
            Strings paths;
            for(auto& f:p.fields)if(f.kind==ConfigPath)paths.push_back(unhex(receive()));
            send("setPreview "+std::to_string(paths.size())+" "+hex(p.commandPreview(paths))+"\n");
            line=receive();
        }
        require(line.size()==1&&line[0]>='0'&&line[0]<='5',"Unknown Tk action.");
        auto action=Action(line[0]-'0');
        for(auto& f:p.fields) {
            auto s=unhex(receive());
            if(f.kind!=Preview && f.kind!=Locked && f.kind!=FileStatus && f.kind!=DisabledCheck)f.value=s;
        }
        return action;
    }
};
} // namespace gui
