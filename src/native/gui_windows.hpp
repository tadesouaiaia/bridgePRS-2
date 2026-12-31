#pragma once
#define NOMINMAX
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <shobjidl.h>
#include <shellapi.h>
#include <commctrl.h>

namespace gui {
// The executable stays a console program. Only the optional setup window
// needs COM and the Windows common file/folder dialogs.
struct Window {
    HWND root=nullptr,tipWindow=nullptr,ldStatus=nullptr,titleLabel=nullptr;
    HMODULE commonControls=nullptr;
    Page* page=nullptr;
    std::vector<HWND> controls;
    string suggested;
    HFONT font=nullptr,heading=nullptr,section=nullptr;
    int result=-1, dpi=96;
    std::map<HWND,size_t> requiredLabels;
    static constexpr DWORD browseId=100,workflowId=200;
    static string previewText(const string& command) {
        string text;
        for(char ch:command){if(ch=='\n')text+='\r';text+=ch;}
        return text;
    }
    void paintBanner(HDC dc) {
        RECT rect{};GetClientRect(root,&rect);rect.bottom=px(bannerHeight);
        auto bg=CreateSolidBrush(RGB(21,56,73));
        FillRect(dc,&rect,bg);DeleteObject(bg);
        drawBridge([&](const BridgePoint* p,int n,int width,bool water){
            POINT pts[101];
            for(int j=0;j<n;++j)pts[j]={LONG((18+p[j].x)*dpi/96+.5),LONG((5+p[j].y)*dpi/96+.5)};
            auto pen=CreatePen(PS_SOLID,px(width),water?RGB(99,220,202):RGB(255,255,255));
            auto old=SelectObject(dc,pen);
            Polyline(dc,pts,n);SelectObject(dc,old);DeleteObject(pen);
        });
        SetTextColor(dc,RGB(255,255,255));SetBkMode(dc,TRANSPARENT);
        auto old=SelectObject(dc,heading);
        rect.left=px(128);
        DrawTextA(dc,"BridgePRS-2",-1,&rect,DT_LEFT|DT_VCENTER|DT_SINGLELINE);
        SelectObject(dc,old);
    }
    void updateProgress() {
        auto& progress=*page->progress;
        auto& output=page->fields[0].value;
        if(!progress.poll(output))return;
        auto box=controls[0];
        SetWindowTextA(box,previewText(output).c_str());
        SendMessageA(box,EM_SETSEL,WPARAM(-1),-1);
        SendMessageA(box,WM_VSCROLL,SB_BOTTOM,0);
        if(progress.done){
            KillTimer(root,1);
            SetWindowTextA(titleLabel,progress.title());
            SetDlgItemTextA(root,IDOK,"Close");
            if(!progress.status)result=Next;
        }
    }
    static LRESULT CALLBACK route(HWND h,UINT msg,WPARAM wp,LPARAM lp) {
        auto self=reinterpret_cast<Window*>(GetWindowLongPtrA(h,GWLP_USERDATA));
        if(self) {
            if(msg==WM_PAINT){
                PAINTSTRUCT paint{};
                auto dc=BeginPaint(h,&paint);
                self->paintBanner(dc);EndPaint(h,&paint);
                return 0;
            }
            if(msg==WM_TIMER && wp==1 && self->page && self->page->progress) {
                self->updateProgress();return 0;
            }
            if(msg==WM_CTLCOLORSTATIC && self->page) {
                auto it=self->requiredLabels.find(HWND(lp));
                if(it!=self->requiredLabels.end() && it->second<self->controls.size() &&
                   GetWindowTextLengthA(self->controls[it->second])==0) {
                    SetTextColor(HDC(wp),RGB(174,39,33));
                    SetBkColor(HDC(wp),GetSysColor(COLOR_BTNFACE));
                    return LRESULT(GetSysColorBrush(COLOR_BTNFACE));
                }
            }
            if(msg==WM_COMMAND && self->page && self->controls.size()==self->page->fields.size()) {
                if(HIWORD(wp)==EN_CHANGE && self->page->commandPreview && HWND(lp)!=self->controls.back()) {
                    Strings paths;
                    for(size_t i=0;i+1<self->controls.size();i++)paths.push_back(textOf(self->controls[i]));
                    auto text=previewText(self->page->commandPreview(paths));
                    SetWindowTextA(self->controls.back(),text.c_str());
                }
                if(HIWORD(wp)==EN_CHANGE && self->ldStatus &&
                   (HWND(lp)==self->controls[0] || HWND(lp)==self->controls[1])) {
                    self->updateLD(HWND(lp)==self->controls[1]);
                }
                if(HIWORD(wp)==CBN_SELCHANGE && LOWORD(wp)==13)self->result=Refresh;
                if(HIWORD(wp)==CBN_SELCHANGE||HIWORD(wp)==EN_CHANGE)
                    for(auto& entry:self->requiredLabels)InvalidateRect(entry.first,nullptr,TRUE);
            }
            if(msg==WM_CLOSE){self->result=Cancel;return 0;}
            if(msg==WM_COMMAND && HIWORD(wp)==EN_KILLFOCUS && self->controls.size()==3 &&
               HWND(lp)==self->controls[1])self->suggestOutput();
            if(msg==WM_COMMAND && HIWORD(wp)==BN_CLICKED) {
                auto id=LOWORD(wp);
                if(id==IDCANCEL)self->result=Cancel;
                else if(id==IDOK)self->result=Next;
                else if(id==10)self->result=Back;
                else if(id==11)self->result=Extra;
                else if(id==12)self->result=RemoveBase;
                else if(id>=browseId && id<browseId+self->controls.size())self->browse(id-browseId);
                return 0;
            }
        }
        return DefWindowProcA(h,msg,wp,lp);
    }
    int px(int n) const {return MulDiv(n,dpi,96);}
    Window() {
        SetProcessDPIAware();
        require(SUCCEEDED(CoInitializeEx(nullptr,COINIT_APARTMENTTHREADED)),"Cannot initialize Windows file dialogs.");
        WNDCLASSA wc{};
        wc.lpfnWndProc=route;wc.hInstance=GetModuleHandleA(nullptr);
        wc.hCursor=LoadCursorA(nullptr,MAKEINTRESOURCEA(32512));
        wc.hbrBackground=reinterpret_cast<HBRUSH>(COLOR_BTNFACE+1);
        wc.lpszClassName="BridgePRS2Setup";
        require(RegisterClassA(&wc)!=0,"Cannot register the Windows setup window.");
        HDC screen=GetDC(nullptr);
        dpi=GetDeviceCaps(screen,LOGPIXELSY);ReleaseDC(nullptr,screen);
        RECT area{};
        SystemParametersInfoA(SPI_GETWORKAREA,0,&area,0);
        int cap=(area.bottom-area.top-50)*96/(730+bannerHeight);
        if(cap>0 && dpi>cap)dpi=cap;
        auto face=[&](int size,int weight){
            return CreateFontA(-px(size),0,0,0,weight,0,0,0,DEFAULT_CHARSET,0,0,CLEARTYPE_QUALITY,0,"Segoe UI");
        };
        font=face(15,FW_NORMAL);heading=face(22,FW_SEMIBOLD);
        section=CreateFontA(-px(15),0,0,0,FW_SEMIBOLD,TRUE,0,0,DEFAULT_CHARSET,0,0,CLEARTYPE_QUALITY,0,"Segoe UI");
        DWORD style=WS_CAPTION|WS_SYSMENU|WS_MINIMIZEBOX;
        RECT frame{0,0,px(710),px(650+bannerHeight)};
        AdjustWindowRect(&frame,style,FALSE);
        int w=frame.right-frame.left,h=frame.bottom-frame.top;
        root=CreateWindowExA(0,wc.lpszClassName,"BridgePRS-2",style,
                            (area.left+area.right-w)/2,(area.top+area.bottom-h)/2,
                            w,h,nullptr,nullptr,wc.hInstance,nullptr);
        require(root!=nullptr,"Cannot open the Windows desktop.");
        SetWindowLongPtrA(root,GWLP_USERDATA,reinterpret_cast<LONG_PTR>(this));
        // Load the system control class without adding a link dependency.
        commonControls=LoadLibraryExA("comctl32.dll",nullptr,LOAD_LIBRARY_SEARCH_SYSTEM32);
    }
    ~Window() {
        DestroyWindow(root);DeleteObject(font);DeleteObject(heading);DeleteObject(section);
        if(commonControls)FreeLibrary(commonControls);
        CoUninitialize();
    }
    static string textOf(HWND c) {
        string s(GetWindowTextLengthA(c)+1,'\0');
        s.resize(GetWindowTextA(c,s.data(),int(s.size())));
        return s;
    }
    void updateLD(bool folderChanged) {
        auto& options=page->fields[2].options;
        auto box=controls[2];
        if(folderChanged) {
            try { options=ld_panel::discover(clean(textOf(controls[1]))); }
            catch(const std::exception&) { options.clear(); }
            SendMessageA(box,CB_RESETCONTENT,0,0);
            for(auto& name:options)SendMessageA(box,CB_ADDSTRING,0,LPARAM(name.c_str()));
            EnableWindow(box,!options.empty());
            SetWindowTextA(ldStatus,ld_panel::summary(options).c_str());
        }
        auto name=ld_panel::match(options,textOf(controls[0]));
        auto choice=std::find(options.begin(),options.end(),name);
        SendMessageA(box,CB_SETCURSEL,choice==options.end()?-1:choice-options.begin(),0);
    }
    void suggestOutput() {
        if(!page || page->fields.front().kind!=Workflows || controls.size()!=3 ||
           textOf(controls[2])!=suggested)return;
        suggested=nextOutput(textOf(controls[1]));
        SetWindowTextA(controls[2],suggested.c_str());
    }
    void browse(size_t index) {
        bool save=page->fields[index].kind==ConfigPath;
        IFileDialog* dlg=nullptr;
        if(FAILED(CoCreateInstance(save?CLSID_FileSaveDialog:CLSID_FileOpenDialog,nullptr,CLSCTX_INPROC_SERVER,IID_PPV_ARGS(&dlg)))) {
            MessageBoxA(root,"Enter the file path directly.","File picker unavailable",MB_ICONERROR);return;
        }
        const auto& field=page->fields[index];
        if(field.kind==GwasFile||field.kind==BedFile) {
            std::wstring title(field.tooltip.begin(),field.tooltip.end());
            dlg->SetTitle(title.c_str());
        }
        DWORD flags=0;
        dlg->GetOptions(&flags);
        if(save) {
            dlg->SetFileName(fs::path(textOf(controls[index])).filename().c_str());
            dlg->SetDefaultExtension(L"config");
            dlg->SetTitle(L"Save configuration as");
            flags&=~FOS_OVERWRITEPROMPT;
        } else flags|=field.kind==Folder?FOS_PICKFOLDERS:FOS_FILEMUSTEXIST;
        dlg->SetOptions(flags|FOS_FORCEFILESYSTEM|FOS_PATHMUSTEXIST);
        IShellItem* item=nullptr;
        if(SUCCEEDED(dlg->Show(root))&&SUCCEEDED(dlg->GetResult(&item))) {
            PWSTR name=nullptr;
            if(SUCCEEDED(item->GetDisplayName(SIGDN_FILESYSPATH,&name))) {
                SetWindowTextW(controls[index],name);CoTaskMemFree(name);
                if(index==1&&!save)suggestOutput();
                if(page->fields[index].kind==GwasFile||page->fields[index].kind==BedFile)result=Refresh;
            }
            item->Release();
        }
        dlg->Release();
    }
    HWND add(const char* klass,const string& text,DWORD style,int x,int y,int w,int h,
             int id=0,bool title=false) {
        HWND child=CreateWindowExA(0,klass,text.c_str(),WS_CHILD|WS_VISIBLE|style,px(x),px(y),
              px(w),px(h),root,reinterpret_cast<HMENU>(INT_PTR(id)),GetModuleHandleA(nullptr),nullptr);
        require(child!=nullptr,"Cannot create a setup control.");
        SendMessageA(child,WM_SETFONT,WPARAM(title?heading:font),TRUE);
        return child;
    }
    void attachTip(HWND control,const string& text) {
        if(text.empty()||!commonControls)return;
        if(!tipWindow) {
            tipWindow=CreateWindowExA(WS_EX_TOPMOST,TOOLTIPS_CLASSA,nullptr,WS_POPUP|TTS_ALWAYSTIP|TTS_NOPREFIX,
                                    CW_USEDEFAULT,CW_USEDEFAULT,CW_USEDEFAULT,CW_USEDEFAULT,root,nullptr,GetModuleHandleA(nullptr),nullptr);
            if(!tipWindow)return;
            SendMessageA(tipWindow,TTM_SETMAXTIPWIDTH,0,px(410));
        }
        TOOLINFOA tool{};
        tool.cbSize=sizeof(tool);
        tool.hwnd=root;tool.uFlags=TTF_IDISHWND|TTF_SUBCLASS;
        tool.uId=reinterpret_cast<UINT_PTR>(control);
        tool.lpszText=const_cast<char*>(text.c_str());
        SendMessageA(tipWindow,TTM_ADDTOOLA,0,reinterpret_cast<LPARAM>(&tool));
    }
    Action show(Page& p) {
        SendMessageA(root,WM_SETREDRAW,FALSE,0);
        page=nullptr;ldStatus=nullptr;
        while(auto child=GetWindow(root,GW_CHILD))DestroyWindow(child);
        controls.clear();requiredLabels.clear();result=-1;
        page=&p;
        if(p.fields.front().kind==Workflows)suggested=nextOutput(p.fields[1].value);
        titleLabel=add("STATIC",p.title,SS_NOPREFIX,22,bannerHeight+14,660,33,0,true);
        if(!p.tip.empty())add("STATIC",p.tip,SS_NOPREFIX,22,bannerHeight+48,665,p.fields.front().name=="Name"?32:63);
        bool data=p.fields.front().name=="Name";
        int y=bannerHeight+(p.tip.empty()?60:data?80:119);
        int boxes=0,index=0;
        for(auto& f:p.fields)if(f.kind==Column)++boxes;
        for(auto& f:p.fields) {
            HWND c;
            string group=f.name=="Name"?"Population":f.name=="Outcome"?"GWAS Data":
                f.kind==Preview&&!p.progress?"Command":
                f.kind==Column && !index?"Column names":
                f.name=="Common SNP list"?"Optional inputs":
                f.name=="Genotype layout" && controls.size()==3?"Target scoring":"";
            if(!group.empty()){
                auto label=add("STATIC",group,SS_NOPREFIX,22,y+1,174,20);
                SendMessageA(label,WM_SETFONT,WPARAM(section),TRUE);
                add("STATIC","",SS_ETCHEDHORZ,200,y+10,488,2);
                y+=22;
            }
            if(f.kind==Workflows) {
                c=nullptr;
                for(size_t j=0;j<f.options.size();++j) {
                    auto& name=f.options[j];
                    auto radio=add("BUTTON",std::to_string(j+1)+". "+name,
                                   BS_AUTORADIOBUTTON|(j==0?WS_GROUP:0)|(f.value==name?WS_TABSTOP:0),
                                   22,y,346,30,workflowId+int(j));
                    add("STATIC",workflowInputs.at(name),SS_NOPREFIX,370,y+6,320,25);
                    if(f.value==name) {
                        SendMessageA(radio,BM_SETCHECK,BST_CHECKED,0);
                        c=radio;
                    }
                    y+=44;
                }
                require(c!=nullptr,"Choose a workflow.");
            } else if(f.kind==Check||f.kind==DisabledCheck) {
                c=add("BUTTON",f.name,BS_AUTOCHECKBOX|(f.kind==Check?WS_TABSTOP:WS_DISABLED),22,y,666,28,14);
                if(f.value=="Yes")SendMessageA(c,BM_SETCHECK,BST_CHECKED,0);
                attachTip(c,f.tooltip);
            } else if(f.kind==Preview) {
                int height=p.progress?525:310;
                c=add("EDIT",previewText(f.value),WS_TABSTOP|WS_BORDER|ES_MULTILINE|ES_READONLY|WS_VSCROLL,22,y,666,height);
                controls.push_back(c);y+=height+4;continue;
            } else if(f.kind==FileStatus) {
                c=add("STATIC",f.value,SS_NOPREFIX,22,y,666,20);
                controls.push_back(c);y+=21;continue;
            } else {
                bool box=f.kind==Column;
                int x=box?22+index*(666/boxes):200;
                int w=box?666/boxes-6:488;
                auto lab=add("STATIC",f.name,SS_NOPREFIX|WS_GROUP,box?x:22,box?y:y+4,box?w:174,22);
                if(box||f.kind==SampleSize||f.kind==LDChoice)requiredLabels[lab]=controls.size();
                if(f.kind==Choice || f.kind==Layout || box || f.kind==LDChoice) {
                    if(f.kind==LDChoice) {
                        w=146;
                        ldStatus=add("STATIC",ld_panel::summary(f.options),SS_NOPREFIX|SS_ENDELLIPSIS,358,y+4,330,22);
                    }
                    c=add("COMBOBOX","",WS_TABSTOP|CBS_DROPDOWNLIST|WS_VSCROLL,x,box?y+21:y,w,185,f.kind==Layout?13:0);
                    if(f.kind==LDChoice && f.options.empty())EnableWindow(c,FALSE);
                    SendMessageA(c,CB_SETDROPPEDWIDTH,px(230),0);
                    for(auto& val:f.options)SendMessageA(c,CB_ADDSTRING,0,LPARAM(val.c_str()));
                    auto item=std::find(f.options.begin(),f.options.end(),f.value);
                    if(item!=f.options.end())SendMessageA(c,CB_SETCURSEL,item-f.options.begin(),0);
                } else {
                    bool gwas=f.kind==GwasFile;
                    bool picker=gwas||f.kind==ConfigPath||f.kind==BedFile||f.kind==File||f.kind==Folder;
                    c=add("EDIT",f.value,WS_BORDER|ES_AUTOHSCROLL|(f.kind==Locked?(p.result?ES_READONLY|WS_TABSTOP:WS_DISABLED):WS_TABSTOP),200,y,picker?386:488,26);
                    if(picker)add("BUTTON","Browse...",WS_TABSTOP,593,y,95,27,browseId+int(controls.size()));
                    if(gwas||f.kind==BedFile||f.kind==ConfigPath) {
                        SendMessageA(c,EM_SETSEL,f.value.size(),f.value.size());
                        SendMessageA(c,EM_SCROLLCARET,0,0);
                    }
                }
                attachTip(c,f.tooltip);
                if(box){controls.push_back(c);if(++index==boxes)y+=54;continue;}
            }
            controls.push_back(c);y+=data?27:32;
        }
        // Make room for conditional binary-outcome fields without covering the footer.
        int footer=p.result?y+18:std::max(602+bannerHeight,y+10);
        RECT window{},client{};
        GetWindowRect(root,&window);
        GetClientRect(root,&client);
        SetWindowPos(root,nullptr,0,0,window.right-window.left,
                     window.bottom-window.top-client.bottom+px(footer+48),SWP_NOMOVE|SWP_NOZORDER);
        if(p.back)add("BUTTON","Back",WS_TABSTOP,22,footer,94,32,10);
        if(!p.removeBase.empty())add("BUTTON",p.removeBase,WS_TABSTOP,125,footer,175,32,12);
        const int nextWidth=p.next.size()>18?220:163;
        const int extraWidth=p.commandPreview?234:165;
        if(!p.extra.empty())add("BUTTON",p.extra,WS_TABSTOP,688-nextWidth-9-extraWidth,footer,extraWidth,32,11);
        add("BUTTON",p.next,WS_TABSTOP|BS_DEFPUSHBUTTON,688-nextWidth,footer,nextWidth,32,IDOK);
        SendMessageA(root,WM_SETREDRAW,TRUE,0);
        ShowWindow(root,SW_SHOW);
        RedrawWindow(root,nullptr,nullptr,RDW_INVALIDATE|RDW_ALLCHILDREN|RDW_ERASE|RDW_UPDATENOW);
        if(!p.error.empty())MessageBoxA(root,p.error.c_str(),"Check inputs",MB_ICONWARNING);
        SetFocus(controls.front());
        if(p.result&&!p.result->pdf.empty()) {
            // Use the registered Windows PDF application. Do not execute a shell command.
            const auto file=fs::path(p.result->pdf).wstring();
            if(reinterpret_cast<INT_PTR>(ShellExecuteW(root,L"open",file.c_str(),nullptr,nullptr,SW_SHOWNORMAL))<=32)
                MessageBoxA(root,"The PDF was saved. Open it with your preferred PDF reader.","BridgePRS-2",MB_ICONINFORMATION);
        }
        if(p.progress)require(SetTimer(root,1,100,nullptr)!=0,"Cannot start the progress display.");
        MSG msg{};
        while(result==-1) {
            if(GetMessageA(&msg,nullptr,0,0)<=0)return Cancel;
            if(!IsDialogMessageA(root,&msg)){TranslateMessage(&msg);DispatchMessageA(&msg);}
        }
        if(p.progress)KillTimer(root,1);
        if(p.progress)ShowWindow(root,SW_HIDE);
        for(size_t i=0;i<controls.size();i++) {
            auto& f=p.fields[i];
            if(f.kind==Preview || f.kind==Locked || f.kind==FileStatus || f.kind==DisabledCheck)continue;
            auto c=controls[i];
            if(f.kind==Check) {
                f.value=SendMessageA(c,BM_GETCHECK,0,0)==BST_CHECKED?"Yes":"No";
                continue;
            }
            if(f.kind==Workflows) {
                for(size_t j=0;j<f.options.size();++j)
                    if(IsDlgButtonChecked(root,workflowId+int(j))==BST_CHECKED)f.value=f.options[j];
                continue;
            }
            if(f.kind==Choice || f.kind==Layout || f.kind==Column || f.kind==LDChoice) {
                auto k=SendMessageA(c,CB_GETCURSEL,0,0);
                if(k<0 && (f.kind==Column || f.kind==LDChoice)){f.value.clear();continue;}
                require(k>=0 && size_t(k)<f.options.size(),"Choose a value in the list.");
                f.value=f.options[size_t(k)];
                continue;
            }
            f.value=textOf(c);
        }
        if(tipWindow){DestroyWindow(tipWindow);tipWindow=nullptr;}
        page=nullptr;
        return Action(result);
    }
};
} // namespace gui
