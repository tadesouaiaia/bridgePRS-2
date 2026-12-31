#pragma once
#include "gui_form.hpp"
#import <AppKit/AppKit.h>

// This header is compiled only in gui.cpp on macOS, with Objective-C++ ARC.
namespace gui {struct MacForm;}
@interface BridgeDocumentView : NSView
@end
@implementation BridgeDocumentView
- (BOOL)isFlipped { return YES; }
@end
@interface BridgeBannerView : BridgeDocumentView
@end
@implementation BridgeBannerView
- (void)drawRect:(NSRect)rect {
    [[NSColor colorWithSRGBRed:21/255. green:56/255. blue:73/255. alpha:1] setFill];
    NSRectFill(self.bounds);
    gui::drawBridge([](const gui::BridgePoint* p,int n,int width,bool water){
        auto color=water?[NSColor colorWithSRGBRed:99/255. green:220/255. blue:202/255. alpha:1]:[NSColor whiteColor];
        [color setStroke];
        auto line=[NSBezierPath bezierPath];
        line.lineWidth=width;
        [line moveToPoint:NSMakePoint(18+p[0].x,5+p[0].y)];
        for(int j=1;j<n;++j)[line lineToPoint:NSMakePoint(18+p[j].x,5+p[j].y)];
        [line stroke];
    });
}
@end
@interface BridgeFormActions : NSObject <NSWindowDelegate,NSTextFieldDelegate> {
@public gui::MacForm *form;
}
- (void)choose:(NSControl *)sender;
- (void)browse:(NSButton *)sender;
- (void)navigate:(NSButton *)sender;
- (void)progress:(NSTimer *)timer;
@end

namespace gui {
inline NSString* nsText(const string& text) {
    return [NSString stringWithUTF8String:text.c_str()] ?: @"";
}
inline string cppText(NSString* text) {return [text UTF8String] ?: "";}
struct MacForm: Form {
    NSWindow* window=nil;
    BridgeDocumentView* content=nil;
    BridgeFormActions* actions=nil;
    NSMutableArray* fields=nil;
    NSMutableArray* labels=nil;
    NSTextField* ldStatus=nil;
    NSTextView* command=nil;
    NSTextField* header=nil;
    NSButton* nextButton=nil;
    NSTimer* timer=nil;
    bool busy=true;
    string failed;
    CGFloat y=10;
    static constexpr CGFloat width=840,x=202;
    explicit MacForm(Page& p):Form(p) {
        actions=[BridgeFormActions new];
        actions->form=this;
        fields=[NSMutableArray array];labels=[NSMutableArray array];
        for(size_t i=0;i<values.size();++i) {
            [fields addObject:[NSNull null]];[labels addObject:[NSNull null]];
        }
    }
    ~MacForm() {
        busy=true;
        [timer invalidate];
        actions->form=nullptr;
        window.delegate=nil;
        [window orderOut:nil];
        [window close];
    }
    NSTextField* label(const string& s,CGFloat left,CGFloat top,CGFloat w,CGFloat height=22) {
        auto text=[NSTextField labelWithString:nsText(s)];
        text.frame=NSMakeRect(left,top,w,height);
        text.lineBreakMode=NSLineBreakByTruncatingTail;
        [content addSubview:text];
        return text;
    }
    void message(const string& s,bool error=false) {
        if(s.empty())return;
        auto text=[NSTextField wrappingLabelWithString:nsText(s)];
        text.frame=NSMakeRect(0,y,width,20);
        text.preferredMaxLayoutWidth=width;
        auto h=std::max<CGFloat>(22,text.fittingSize.height);
        text.frame=NSMakeRect(0,y,width,h);
        text.textColor=error?[NSColor systemRedColor]:[NSColor secondaryLabelColor];
        [content addSubview:text];y+=h+5;
    }
    NSButton* button(NSView* parent,const string& title,SEL selector,NSInteger tag) {
        NSButton* b=[NSButton buttonWithTitle:nsText(title) target:actions action:selector];
        b.tag=tag;
        [b sizeToFit];[parent addSubview:b];
        return b;
    }
    void mark(size_t i) {
        if(required(page.fields[i].kind)) {
            NSTextField* name=labels[i];
            name.textColor=values[i].empty()?[NSColor systemRedColor]:[NSColor labelColor];
        }
    }
    void redraw(size_t i){
        const auto& f=page.fields[i];
        if(combo(f.kind)) {
            NSPopUpButton* box=fields[i];
            [box removeAllItems];
            for(const auto& title:f.options) {
                // Use separate items so that identical headings keep their indices.
                [box.menu addItemWithTitle:nsText(title) action:NULL keyEquivalent:@""];
            }
            [box selectItemAtIndex:selected(i)];
            box.enabled=!f.options.empty();
            if(f.kind==LDChoice)ldStatus.stringValue=nsText(ld_panel::summary(f.options));
        }else if(f.kind==Preview)command.string=nsText(values[i]);
        else [(NSTextField*)fields[i] setStringValue:nsText(values[i])];
        mark(i);
    }
    void update(size_t i,string value) {
        busy=true;
        int dependent=change(i,value);
        mark(i);
        if(dependent>=0)redraw(dependent);
        busy=false;
    }
    void changed(NSControl* sender,bool enter=false) {
        if(busy)return;
        @autoreleasepool {
            try {
                const size_t i=sender.tag;
                auto& f=page.fields.at(i);
                if(f.kind==Workflows)update(i,cppText([(NSButton*)sender title]));
                else if(combo(f.kind)) {
                    NSInteger index=[(NSPopUpButton*)sender indexOfSelectedItem];
                    update(i,index<0?"":f.options.at(size_t(index)));
                }else if(check(f.kind))update(i,[(NSButton*)sender state]==NSControlStateValueOn?"Yes":"No");
                else update(i,cppText(sender.stringValue));
                if(f.kind==Layout||(enter&&inspect(f.kind)))[NSApp stopModalWithCode:Refresh+1];
            }catch(const std::exception& e){failed=e.what();[NSApp abortModal];}
        }
    }
    void browse(size_t i) {
        try {
            auto kind=page.fields.at(i).kind;
            fs::path path=fs::absolute(values[i].empty()?fs::path("."):fs::path(values[i]));
            NSSavePanel* panel=nil;
            if(kind==ConfigPath){
                panel=[NSSavePanel savePanel];
                panel.nameFieldStringValue=nsText(path.filename().string());
                panel.prompt=@"Select path";
            }else{
                NSOpenPanel* open=[NSOpenPanel openPanel];
                open.canChooseDirectories=kind==Folder;
                open.canChooseFiles=kind!=Folder;
                open.allowsMultipleSelection=NO;
                panel=open;
            }
            panel.title=nsText(page.fields[i].name);
            panel.directoryURL=[NSURL fileURLWithPath:nsText((fs::is_directory(path)?path:path.parent_path()).string()) isDirectory:YES];
            if([panel runModal]!=NSModalResponseOK || !panel.URL)return;
            update(i,cppText(panel.URL.path));redraw(i);
            if(inspect(kind))[NSApp stopModalWithCode:Refresh+1];
        }catch(const std::exception& e){failed=e.what();[NSApp abortModal];}
    }
    void row(size_t i, int col=-1) {
        const auto& f=page.fields[i];
        if(f.kind==Workflows){
            for(const auto& name:f.options){
                NSButton* radio=[NSButton radioButtonWithTitle:nsText(name) target:actions action:@selector(choose:)];
                radio.frame=NSMakeRect(0,y,405,28);
                radio.tag=i;
                radio.state=values[i]==name?NSControlStateValueOn:NSControlStateValueOff;
                [content addSubview:radio];label(workflowInputs.at(name),407,y+5,width-407);y+=38;
            }
            return;
        }
        if(f.kind==FileStatus){message(values[i]);return;}
        if(f.kind==Preview){
            const CGFloat boxHeight=page.progress?std::min<CGFloat>(480,[NSScreen mainScreen].visibleFrame.size.height-300):295;
            NSScrollView* scroller=[[NSScrollView alloc] initWithFrame:NSMakeRect(0,y,width,boxHeight)];
            scroller.hasVerticalScroller=YES;
            scroller.borderType=NSBezelBorder;
            command=[[NSTextView alloc] initWithFrame:NSMakeRect(0,0,width-22,boxHeight)];
            command.editable=NO;command.selectable=YES;command.richText=NO;
            command.verticallyResizable=YES;command.horizontallyResizable=NO;
            command.autoresizingMask=NSViewWidthSizable;
            command.textContainer.widthTracksTextView=YES;
            command.font=[NSFont userFixedPitchFontOfSize:13];
            command.textContainerInset=NSMakeSize(8,8);
            scroller.documentView=command;
            redraw(i);[content addSubview:scroller];y+=boxHeight+10;
            return;
        }
        if(check(f.kind)){
            NSButton* c=[NSButton checkboxWithTitle:nsText(f.name) target:actions action:@selector(choose:)];
            c.enabled=f.kind==Check;c.tag=i;c.toolTip=nsText(f.tooltip);
            c.frame=NSMakeRect(0,y,width,25);
            c.state=f.value=="Yes"?NSControlStateValueOn:NSControlStateValueOff;
            fields[i]=c;[content addSubview:c];y+=34;
            return;
        }
        const CGFloat step=width/5;
        const CGFloat left=col<0?x:step*col;
        const CGFloat w=col>=0?step-6:f.kind==LDChoice?180:width-x-(chooser(f.kind)?108:0);
        auto name=label(f.name,col<0?0:left,y+4,col<0?x-8:w);
        labels[i]=name;
        NSRect frame=NSMakeRect(left,col<0?y:y+23,w,25);
        NSControl* control=nil;
        if(combo(f.kind)){
            auto c=[[NSPopUpButton alloc] initWithFrame:frame pullsDown:NO];
            c.target=actions;c.action=@selector(choose:);
            if(f.kind==LDChoice)ldStatus=label("",left+w+12,y+4,width-x-w-12);
            control=c;
        }else{
            auto c=[[NSTextField alloc] initWithFrame:frame];
            c.editable=f.kind!=Locked;c.enabled=f.kind!=Locked||page.result;
            if(page.result)c.selectable=YES;
            c.usesSingleLineMode=YES;c.delegate=actions;
            if(inspect(f.kind)){c.target=actions;c.action=@selector(choose:);}
            control=c;
        }
        control.tag=i;fields[i]=control;
        if(!f.tooltip.empty())control.toolTip=name.toolTip=nsText(f.tooltip);
        [content addSubview:control];redraw(i);
        if(chooser(f.kind)){
            auto b=button(content,"Browse…",@selector(browse:),i);
            b.frame=NSMakeRect(width-104,y-2,103,31);
        }
        if(col<0)y+=32;
    }
    void progress() {
        auto& progress=*page.progress;
        if(!progress.poll(values[0]))return;
        redraw(0);
        [command scrollRangeToVisible:NSMakeRange(command.string.length,0)];
        if(progress.done) {
            [timer invalidate];
            header.stringValue=nsText(progress.title());
            nextButton.title=@"Close";
            if(!progress.status)[NSApp stopModalWithCode:Next+1];
        }
    }
    Action run() {
        content=[[BridgeDocumentView alloc] initWithFrame:NSMakeRect(0,0,width,1)];
        message(page.error,true);message(page.tip);
        for(size_t i=0;i<values.size();++i){
            auto title=section(i);
            if(!title.empty()){
                y+=5;
                auto h=label(title,0,y,width);
                h.font=[NSFont boldSystemFontOfSize:14];h.textColor=[NSColor systemTealColor];y+=24;
            }
            if(page.fields[i].kind==Column){
                int col=0;
                while(i<values.size()&&page.fields[i].kind==Column) {
                    if(col==5){col=0;y+=53;}
                    row(i++,col++);
                }
                --i;y+=53;
            }else row(i);
        }
        if(page.result&&!page.result->pdf.empty()) {
            NSString* file=nsText(page.result->pdf);
            auto image=[[NSImage alloc] initWithContentsOfFile:file];
            if(image) {
                auto h=std::min<CGFloat>(720,std::max<CGFloat>(240,[NSScreen mainScreen].visibleFrame.size.height-y-270));
                auto view=[[NSImageView alloc] initWithFrame:NSMakeRect(0,y,width,h)];
                view.image=image;
                view.imageScaling=NSImageScaleProportionallyUpOrDown;
                [content addSubview:view];
                y+=h;
            }else [[NSWorkspace sharedWorkspace] openURL:[NSURL fileURLWithPath:file isDirectory:NO]];
        }
        const CGFloat height=std::min<CGFloat>([NSScreen mainScreen].visibleFrame.size.height-90,y+110+bannerHeight);
        [content setFrameSize:NSMakeSize(width,y+6)];
        window=[[NSWindow alloc] initWithContentRect:NSMakeRect(0,0,width+60,height)
            styleMask:NSWindowStyleMaskTitled|NSWindowStyleMaskClosable backing:NSBackingStoreBuffered defer:NO];
        window.title=@"BridgePRS-2";window.releasedWhenClosed=NO;window.delegate=actions;
        NSView* root=window.contentView;
        auto banner=[[BridgeBannerView alloc] initWithFrame:NSMakeRect(0,height-bannerHeight,width+60,bannerHeight)];
        auto name=[NSTextField labelWithString:@"BridgePRS-2"];
        name.font=[NSFont boldSystemFontOfSize:22];name.textColor=[NSColor whiteColor];
        name.frame=NSMakeRect(128,14,300,30);
        [banner addSubview:name];[root addSubview:banner];
        header=[NSTextField labelWithString:nsText(page.title)];
        header.frame=NSMakeRect(22,height-bannerHeight-40,width,29);header.font=[NSFont boldSystemFontOfSize:21];
        [root addSubview:header];
        NSScrollView* scroll=[[NSScrollView alloc] initWithFrame:NSMakeRect(22,56,width+20,height-100-bannerHeight)];
        scroll.hasVerticalScroller=YES;scroll.autohidesScrollers=YES;
        scroll.drawsBackground=NO;scroll.documentView=content;
        [root addSubview:scroll];
        [content scrollPoint:NSZeroPoint];
        CGFloat edge=width+42,left=18;
        auto add=[&](const string& title,Action a){
            if(title.empty())return;
            NSButton* b=button(root,title,@selector(navigate:),a+1);
            if(a==Back||a==RemoveBase) {
                [b setFrameOrigin:NSMakePoint(left,10)];left+=b.frame.size.width+8;
            }else {
                edge-=b.frame.size.width;
                [b setFrameOrigin:NSMakePoint(edge,10)];edge-=8;
            }
            if(a==Next){nextButton=b;if(!page.progress)b.keyEquivalent=@"\r";}
        };
        add(page.next,Next);add(page.extra,Extra);
        if(page.back)add("Back",Back);
        add(page.removeBase,RemoveBase);
        if(page.progress) {
            timer=[NSTimer timerWithTimeInterval:0.1 target:actions selector:@selector(progress:) userInfo:nil repeats:YES];
            [[NSRunLoop currentRunLoop] addTimer:timer forMode:NSModalPanelRunLoopMode];
        }
        [window center];[window makeKeyAndOrderFront:nil];
        busy=false;
        NSInteger result=[NSApp runModalForWindow:window];
        busy=true;
        if(!failed.empty())throw std::runtime_error(failed);
        return finish(result>0&&result<=RemoveBase+1?Action(result-1):Cancel);
    }
};
struct Window {
    Window() {
        @autoreleasepool {
            [NSApplication sharedApplication];
            [NSApp setActivationPolicy:NSApplicationActivationPolicyRegular];
            NSMenu* menu=[NSMenu new];
            NSMenuItem* item=[menu addItemWithTitle:@"Edit" action:NULL keyEquivalent:@""];
            NSMenu* edit=[[NSMenu alloc] initWithTitle:@"Edit"];
            [edit addItemWithTitle:@"Cut" action:@selector(cut:) keyEquivalent:@"x"];
            [edit addItemWithTitle:@"Copy" action:@selector(copy:) keyEquivalent:@"c"];
            [edit addItemWithTitle:@"Paste" action:@selector(paste:) keyEquivalent:@"v"];
            [edit addItemWithTitle:@"Select All" action:@selector(selectAll:) keyEquivalent:@"a"];
            item.submenu=edit;NSApp.mainMenu=menu;
            [NSApp finishLaunching];[NSApp activateIgnoringOtherApps:YES];
        }
    }
    Action show(Page& page) {
        @autoreleasepool {return MacForm(page).run();}
    }
};
}
@implementation BridgeFormActions
- (void)progress:(NSTimer *)timer {if(form)form->progress();}
- (BOOL)windowShouldClose:(NSWindow *)sender {
    [NSApp stopModalWithCode:gui::Cancel+1];
    return NO;
}
- (void)controlTextDidChange:(NSNotification *)notification {
    if(form)form->changed(notification.object);
}
- (void)choose:(NSControl *)sender {if(form)form->changed(sender,true);}
- (void)browse:(NSButton *)sender {if(form)form->browse(sender.tag);}
- (void)navigate:(NSButton *)sender {[NSApp stopModalWithCode:sender.tag];}
@end
