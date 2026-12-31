#pragma once
#include "gui_form.hpp"
#include <dlfcn.h>
#include <deque>

// GTK 3 is loaded only by the desktop command. Keep the command-line program
// usable on compute nodes and keep GTK development headers out of the build.
namespace gui {
namespace gtk {
using Widget=void*;
using Callback=void(*)();
using Text=const char*;
using W=Widget;
enum { Open=0, Save=1, FolderSelect=2, Accept=-3, Dismiss=-6, AutoScroll=1 };
struct Api {
    void* lib;
    Api():lib(openLibrary()){}
    static void* openLibrary() {
        auto lib=dlopen("libgtk-3.so.0",RTLD_NOW|RTLD_LOCAL);
        if(!lib)throw std::runtime_error(string("The Linux desktop GUI needs GTK 3. ")+dlerror());
        return lib;
    }
    template<class Proc> Proc symbol(Text name) {
        auto fn=dlsym(lib,name);
        if(!fn)throw std::runtime_error(string("The desktop library is missing ")+name);
        return reinterpret_cast<Proc>(fn);
    }
    // C ABI of the small subset of GTK, GLib and GObject used by the wizard.
#define GUI_API(ret,name,...) ret (*name)(__VA_ARGS__)=symbol<ret(*)(__VA_ARGS__)>(#name)
    GUI_API(void,gtk_disable_setlocale,void);
    GUI_API(int,gtk_init_check,int*,char***);
    GUI_API(W,gtk_dialog_new,void);
    GUI_API(W,gtk_drawing_area_new,void);
    GUI_API(void,cairo_set_source_rgb,W,double,double,double);
    GUI_API(void,cairo_paint,W);
    GUI_API(void,cairo_save,W);
    GUI_API(void,cairo_restore,W);
    GUI_API(void,cairo_translate,W,double,double);
    GUI_API(void,cairo_scale,W,double,double);
    GUI_API(void,cairo_rectangle,W,double,double,double,double);
    GUI_API(void,cairo_fill,W);
    GUI_API(int,gtk_widget_get_allocated_width,W);
    GUI_API(int,gtk_widget_get_allocated_height,W);
    GUI_API(void,gtk_label_set_line_wrap_mode,W,int);
    GUI_API(void,gtk_label_set_selectable,W,int);
    GUI_API(char*,g_filename_to_uri,Text,Text,W*);
    GUI_API(char*,g_markup_escape_text,Text,long);
    GUI_API(int,g_app_info_launch_default_for_uri,Text,W,W*);
    GUI_API(void,g_object_unref,W);
    GUI_API(void,cairo_set_line_width,W,double);
    GUI_API(void,cairo_move_to,W,double,double);
    GUI_API(void,cairo_line_to,W,double,double);
    GUI_API(void,cairo_stroke,W);
    GUI_API(void,cairo_select_font_face,W,Text,int,int);
    GUI_API(void,cairo_set_font_size,W,double);
    GUI_API(void,cairo_show_text,W,Text);
    GUI_API(W,gtk_dialog_get_content_area,W);
    GUI_API(void,gtk_window_set_default,W,W);
    GUI_API(void,gtk_widget_set_can_default,W,int);
    GUI_API(void,gtk_box_pack_end,W,W,int,int,unsigned);
    GUI_API(void,gtk_button_set_label,W,Text);
    GUI_API(unsigned,g_timeout_add,unsigned,int(*)(void*),void*);
    GUI_API(int,g_source_remove,unsigned);
    GUI_API(W,gtk_text_buffer_get_insert,W);
    GUI_API(void,gtk_text_view_scroll_mark_onscreen,W,W);
    GUI_API(int,gtk_dialog_run,W);
    GUI_API(void,gtk_dialog_response,W,int);
    GUI_API(void,gtk_window_set_title,W,Text);
    GUI_API(void,gtk_window_set_default_size,W,int,int);
    GUI_API(void,gtk_window_set_position,W,int);
    GUI_API(W,gtk_box_new,int,int);
    GUI_API(void,gtk_box_pack_start,W,W,int,int,unsigned);
    GUI_API(W,gtk_grid_new,void);
    GUI_API(void,gtk_grid_set_column_spacing,W,unsigned);
    GUI_API(void,gtk_grid_set_row_spacing,W,unsigned);
    GUI_API(void,gtk_grid_set_column_homogeneous,W,int);
    GUI_API(void,gtk_grid_attach,W,W,int,int,int,int);
    GUI_API(void,gtk_widget_show_all,W);
    GUI_API(void,gtk_widget_destroy,W);
    GUI_API(void,gtk_widget_set_hexpand,W,int);
    GUI_API(void,gtk_widget_set_vexpand,W,int);
    GUI_API(void,gtk_widget_set_sensitive,W,int);
    GUI_API(void,gtk_widget_set_size_request,W,int,int);
    GUI_API(void,gtk_widget_set_tooltip_text,W,Text);
    GUI_API(void,gtk_widget_set_margin_top,W,int);
    GUI_API(void,gtk_container_set_border_width,W,unsigned);
    GUI_API(void,gtk_container_add,W,W);
    GUI_API(W,gtk_label_new,Text);
    GUI_API(void,gtk_label_set_xalign,W,float);
    GUI_API(void,gtk_label_set_text,W,Text);
    GUI_API(void,gtk_label_set_markup,W,Text);
    GUI_API(void,gtk_label_set_line_wrap,W,int);
    GUI_API(void,gtk_label_set_max_width_chars,W,int);
    GUI_API(W,gtk_entry_new,void);
    GUI_API(void,gtk_entry_set_text,W,Text);
    GUI_API(Text,gtk_entry_get_text,W);
    GUI_API(void,gtk_entry_set_activates_default,W,int);
    GUI_API(void,gtk_editable_set_position,W,int);
    GUI_API(W,gtk_button_new_with_label,Text);
    GUI_API(W,gtk_check_button_new_with_label,Text);
    GUI_API(W,gtk_radio_button_new_with_label_from_widget,W,Text);
    GUI_API(void,gtk_toggle_button_set_active,W,int);
    GUI_API(int,gtk_toggle_button_get_active,W);
    GUI_API(W,gtk_combo_box_text_new,void);
    GUI_API(void,gtk_combo_box_text_remove_all,W);
    GUI_API(void,gtk_combo_box_text_append_text,W,Text);
    GUI_API(int,gtk_combo_box_get_active,W);
    GUI_API(void,gtk_combo_box_set_active,W,int);
    GUI_API(W,gtk_file_chooser_dialog_new,Text,W,int,Text,...);
    GUI_API(int,gtk_file_chooser_set_current_folder,W,Text);
    GUI_API(void,gtk_file_chooser_set_current_name,W,Text);
    GUI_API(char*,gtk_file_chooser_get_filename,W);
    GUI_API(W,gtk_scrolled_window_new,W,W);
    GUI_API(void,gtk_scrolled_window_set_policy,W,int,int);
    GUI_API(W,gtk_text_view_new,void);
    GUI_API(W,gtk_text_view_get_buffer,W);
    GUI_API(void,gtk_text_view_set_editable,W,int);
    GUI_API(void,gtk_text_view_set_monospace,W,int);
    GUI_API(void,gtk_text_view_set_wrap_mode,W,int);
    GUI_API(void,gtk_text_buffer_set_text,W,Text,int);
    GUI_API(unsigned long,g_signal_connect_data,W,Text,Callback,void*,void(*)(void*,void*),int);
    GUI_API(void,g_free,void*);
    GUI_API(int,gtk_events_pending,void);
    GUI_API(int,gtk_main_iteration_do,int);
#undef GUI_API
    // GTK registers process-wide types and callbacks. Keep it loaded until exit.
};
inline Api& api(){static Api instance;return instance;}

inline int paintBanner(W,W cr,void* ptr) noexcept {
    auto& g=*static_cast<Api*>(ptr);
    g.cairo_set_source_rgb(cr,21/255.,56/255.,73/255.);
    g.cairo_paint(cr);
    drawBridge([&](const BridgePoint* p,int n,int width,bool water){
        if(water)g.cairo_set_source_rgb(cr,99/255.,220/255.,202/255.);
        else g.cairo_set_source_rgb(cr,1,1,1);
        g.cairo_set_line_width(cr,width);
        g.cairo_move_to(cr,18+p[0].x,5+p[0].y);
        for(int i=1;i<n;++i)g.cairo_line_to(cr,18+p[i].x,5+p[i].y);
        g.cairo_stroke(cr);
    });
    g.cairo_set_source_rgb(cr,1,1,1);
    g.cairo_select_font_face(cr,"Sans",0,1);
    g.cairo_set_font_size(cr,22);
    g.cairo_move_to(cr,128,37);
    g.cairo_show_text(cr,"BridgePRS-2");
    return 1;
}

// Poppler is optional. Without its GTK-compatible library, the desktop
// viewer opens the very same saved PDF. Fitting and PDF generation are native.
struct PdfPreview {
    W document=nullptr,first=nullptr;
    void (*render)(W,W)=nullptr;
    double width=0,height=0;
    bool load(Text uri){
        static auto lib=dlopen("libpoppler-glib.so.8",RTLD_NOW|RTLD_LOCAL);
        if(!lib)return false;
        auto open=reinterpret_cast<W(*)(Text,Text,W*)>(dlsym(lib,"poppler_document_new_from_file"));
        auto page=reinterpret_cast<W(*)(W,int)>(dlsym(lib,"poppler_document_get_page"));
        auto size=reinterpret_cast<void(*)(W,double*,double*)>(dlsym(lib,"poppler_page_get_size"));
        render=reinterpret_cast<void(*)(W,W)>(dlsym(lib,"poppler_page_render"));
        if(!open||!page||!size||!render)return false;
        document=open(uri,nullptr,nullptr);
        if(!document)return false;
        first=page(document,0);
        if(!first)return false;
        size(first,&width,&height);
        return width>0&&height>0;
    }
    ~PdfPreview(){
        if(first)api().g_object_unref(first);
        if(document)api().g_object_unref(document);
    }
    void paint(W cr,int w,int h)const {
        if(w<1||h<1)return;
        auto& g=api();
        g.cairo_save(cr);
        const double k=std::min(w/width,h/height);
        g.cairo_translate(cr,(w-width*k)/2,(h-height*k)/2);
        g.cairo_scale(cr,k,k);
        g.cairo_set_source_rgb(cr,1,1,1);
        g.cairo_rectangle(cr,0,0,width,height);
        g.cairo_fill(cr);
        render(first,cr);
        g.cairo_restore(cr);
    }
    static int draw(W area,W cr,void* ptr) noexcept {
        auto& g=api();
        static_cast<PdfPreview*>(ptr)->paint(cr,g.gtk_widget_get_allocated_width(area),g.gtk_widget_get_allocated_height(area));
        return 1;
    }
};
struct DialogForm:Form {
    Api& g;
    W dialog=nullptr,ldStatus=nullptr;
    std::vector<W> controls,labels;
    struct Event {DialogForm& form;size_t index;int option;};
    std::deque<Event> events;
    W titleLabel=nullptr,nextButton=nullptr;
    unsigned timer=0;
    PdfPreview pdf;
    bool busy=true;
    string failure;
    explicit DialogForm(Page& p):Form(p),g(api()),controls(values.size()),labels(values.size()){
    }
    ~DialogForm(){
        busy=true;
        if(timer)g.g_source_remove(timer);
        if(dialog)g.gtk_widget_destroy(dialog);
    }
    static void route(W widget,void* ptr) noexcept {
        auto& e=*static_cast<Event*>(ptr);
        auto& w=e.form;
        if(w.busy)return;
        if(e.option==-4){w.g.gtk_dialog_response(w.dialog,int(e.index)+1);return;}
        try { w.onEvent(widget,e.index,e.option); }
        catch(const std::exception& ex) {
            w.failure=ex.what();
            w.g.gtk_dialog_response(w.dialog,Cancel+1);
        }
    }
    void bind(W widget,Text signal,size_t i,int option=-1) {
        events.push_back({*this,i,option});
        g.g_signal_connect_data(widget,signal,reinterpret_cast<Callback>(&route),&events.back(),nullptr,0);
    }
    W label(const string& text,bool wrap=false) {
        W w=g.gtk_label_new(text.c_str());
        g.gtk_label_set_xalign(w,0);
        if(wrap){g.gtk_label_set_line_wrap(w,1);g.gtk_label_set_max_width_chars(w,82);}
        return w;
    }
    W heading(const string& text,bool title=false) {
        W l=label("");
        // Headings are fixed wizard strings, never filenames or user input.
        string mark=title?"<span size='x-large' weight='bold'>"+text+"</span>":
            "<span weight='bold' style='italic' foreground='#128475'>"+text+"</span>";
        g.gtk_label_set_markup(l,mark.c_str());
        g.gtk_widget_set_margin_top(l,title?0:6);
        return l;
    }
    W scroll(W inner) {
        W sw=g.gtk_scrolled_window_new(nullptr,nullptr);
        g.gtk_scrolled_window_set_policy(sw,AutoScroll,AutoScroll);
        g.gtk_container_add(sw,inner);
        return sw;
    }
    void requiredLabel(size_t i) {
        auto& f=page.fields[i];
        if(!required(f.kind) || !labels[i])return;
        if(values[i].empty()) {
            const string mark="<span weight='bold' foreground='#d44343'>"+f.name+"</span>";
            g.gtk_label_set_markup(labels[i],mark.c_str());
        } else g.gtk_label_set_text(labels[i],f.name.c_str());
    }
    void redraw(size_t i) {
        W c=controls[i];
        const auto& f=page.fields[i];
        if(combo(f.kind)){
            g.gtk_combo_box_text_remove_all(c);
            for(const auto& item:f.options)g.gtk_combo_box_text_append_text(c,item.c_str());
            g.gtk_combo_box_set_active(c,selected(i));
            g.gtk_widget_set_sensitive(c,!f.options.empty());
            if(f.kind==LDChoice)g.gtk_label_set_text(ldStatus,ld_panel::summary(f.options).c_str());
        } else if(f.kind==Preview){
            g.gtk_text_buffer_set_text(g.gtk_text_view_get_buffer(c),values[i].c_str(),-1);
        } else {
            g.gtk_entry_set_text(c,values[i].c_str());
            if(chooser(f.kind))g.gtk_editable_set_position(c,-1);
        }
        requiredLabel(i);
    }
    void browse(size_t i) {
        const auto& f=page.fields[i];
        const int mode=f.kind==Folder?FolderSelect:(f.kind==ConfigPath?Save:Open);
        const auto path=fs::absolute(values[i].empty()?fs::path("."):fs::path(values[i]));
        const auto parent=fs::is_directory(path)?path:path.parent_path();
        auto fc=g.gtk_file_chooser_dialog_new(f.name.c_str(),dialog,mode,"Cancel",Dismiss,
                          mode==Save?"Select path":"Choose",Accept,static_cast<Text>(nullptr));
        g.gtk_file_chooser_set_current_folder(fc,parent.c_str());
        if(mode==Save)g.gtk_file_chooser_set_current_name(fc,path.filename().c_str());
        char* selection=g.gtk_dialog_run(fc)==Accept?g.gtk_file_chooser_get_filename(fc):nullptr;
        g.gtk_widget_destroy(fc);
        if(!selection)return;
        g.gtk_entry_set_text(controls[i],selection);
        g.g_free(selection);
        g.gtk_editable_set_position(controls[i],-1);
        if(inspect(f.kind))g.gtk_dialog_response(dialog,Refresh+1);
    }
    void onEvent(W w,size_t i,int option) {
        const auto& f=page.fields.at(i);
        if(option==-2){browse(i);return;}
        if(option==-3){g.gtk_dialog_response(dialog,Refresh+1);return;}
        string value;
        if(f.kind==Workflows){
            if(!g.gtk_toggle_button_get_active(w))return;
            value=f.options.at(option);
        }else if(combo(f.kind)){
            int n=g.gtk_combo_box_get_active(w);
            if(n>=0)value=f.options.at(n);
        }else if(check(f.kind))value=g.gtk_toggle_button_get_active(w)?"Yes":"No";
        else value=g.gtk_entry_get_text(w);
        busy=true;
        int dependent=change(i,value);
        requiredLabel(i);
        if(dependent>=0)redraw(dependent);
        busy=false;
        if(f.kind==Layout)g.gtk_dialog_response(dialog,Refresh+1);
    }
    void field(W grid,int row,size_t i) {
        auto& f=page.fields[i];
        auto& c=controls[i];
        if(f.kind==Workflows){
            W first=nullptr;
            for(size_t j=0;j<f.options.size();++j) {
                auto item=g.gtk_radio_button_new_with_label_from_widget(first,f.options[j].c_str());
                if(!first)first=item;
                g.gtk_toggle_button_set_active(item,f.value==f.options[j]);
                g.gtk_grid_attach(grid,item,0,row+int(j),1,1);
                g.gtk_grid_attach(grid,label(workflowInputs.at(f.options[j])),1,row+int(j),2,1);
                bind(item,"toggled",i,int(j));
            }
            return;
        }
        if(f.kind==Preview) {
            c=g.gtk_text_view_new();
            g.gtk_text_view_set_editable(c,0);
            g.gtk_text_view_set_monospace(c,1);
            g.gtk_text_view_set_wrap_mode(c,3);
            redraw(i);
            auto box=scroll(c);
            g.gtk_widget_set_size_request(box,-1,page.progress?120:300);
            g.gtk_widget_set_hexpand(box,1);
            g.gtk_widget_set_vexpand(box,1);
            g.gtk_grid_attach(grid,box,0,row,3,1);
            return;
        }
        if(f.kind==FileStatus){
            g.gtk_grid_attach(grid,label(f.value,true),1,row,2,1);
            return;
        }
        if(check(f.kind)){
            c=g.gtk_check_button_new_with_label(f.name.c_str());
            g.gtk_toggle_button_set_active(c,f.value=="Yes");
            g.gtk_widget_set_sensitive(c,f.kind==Check);
            bind(c,"toggled",i);
            g.gtk_grid_attach(grid,c,0,row,3,1);
        } else {
            const bool col=f.kind==Column;
            const bool ld=f.kind==LDChoice;
            labels[i]=label(f.name);
            if(ld)ldStatus=label("",true);
            c=combo(f.kind)?g.gtk_combo_box_text_new():g.gtk_entry_new();
            if(f.kind==Locked)g.gtk_widget_set_sensitive(c,0);
            redraw(i);
            bind(c,"changed",i);
            if(!combo(f.kind)){
                if(inspect(f.kind))bind(c,"activate",i,-3);
                else g.gtk_entry_set_activates_default(c,1);
            }
            if(col){
                g.gtk_grid_attach(grid,labels[i],row%5,2*(row/5),1,1);
                g.gtk_grid_attach(grid,c,row%5,2*(row/5)+1,1,1);
            }else{
                g.gtk_grid_attach(grid,labels[i],0,row,1,1);
                W box=g.gtk_box_new(0,10);
                g.gtk_box_pack_start(box,c,!ld,!ld,0);
                if(ld)g.gtk_box_pack_start(box,ldStatus,1,1,0);
                if(chooser(f.kind)){
                    auto browseButton=g.gtk_button_new_with_label("Browse…");
                    bind(browseButton,"clicked",i,-2);
                    g.gtk_box_pack_start(box,browseButton,0,0,0);
                }
                g.gtk_grid_attach(grid,box,1,row,2,1);
            }
            g.gtk_widget_set_hexpand(c,!ld);
            if(!f.tooltip.empty())g.gtk_widget_set_tooltip_text(labels[i],f.tooltip.c_str());
        }
        if(!f.tooltip.empty())g.gtk_widget_set_tooltip_text(c,f.tooltip.c_str());
    }
    W navigation(W bar,const string& text,Action action,bool right) {
        W button=g.gtk_button_new_with_label(text.c_str());
        g.gtk_widget_set_size_request(button,94,-1);
        bind(button,"clicked",action,-4);
        (right?g.gtk_box_pack_end:g.gtk_box_pack_start)(bar,button,0,0,0);
        return button;
    }
    void footer(W body) {
        W bar=g.gtk_box_new(0,8);
        g.gtk_box_pack_start(body,bar,0,0,2);
        if(page.back)navigation(bar,"Back",Back,false);
        if(!page.removeBase.empty())navigation(bar,page.removeBase,RemoveBase,false);
        nextButton=navigation(bar,page.next,Next,true);
        if(!page.extra.empty())navigation(bar,page.extra,Extra,true);
        if(!page.progress) {
            g.gtk_widget_set_can_default(nextButton,1);
            g.gtk_window_set_default(dialog,nextButton);
        }
    }
    static int updateProgress(void* ptr) noexcept {
        auto& form=*static_cast<DialogForm*>(ptr);
        auto& progress=*form.page.progress;
        auto& g=form.g;
        try {
            if(!progress.poll(form.values[0]))return 1;
            form.redraw(0);
            W view=form.controls[0];
            g.gtk_text_view_scroll_mark_onscreen(view,g.gtk_text_buffer_get_insert(g.gtk_text_view_get_buffer(view)));
            if(!progress.done)return 1;
            const auto text=string("<span size='x-large' weight='bold'>")+progress.title()+"</span>";
            g.gtk_label_set_markup(form.titleLabel,text.c_str());
            g.gtk_button_set_label(form.nextButton,"Close");
            if(!progress.status)g.gtk_dialog_response(form.dialog,Next+1);
        } catch(const std::exception& ex) {
            form.failure=ex.what();
            g.gtk_dialog_response(form.dialog,Cancel+1);
        }
        form.timer=0;
        return 0;
    }
    string fileLink(W body,const Field& f) {
        auto path=g.g_filename_to_uri(f.value.c_str(),nullptr,nullptr);
        string uri=path?path:"";
        g.g_free(path);
        auto link=label(f.name+": "+f.value,true);
        g.gtk_label_set_selectable(link,1);
        g.gtk_label_set_line_wrap_mode(link,2);
        if(!uri.empty()){
            auto url=g.g_markup_escape_text(uri.c_str(),-1);
            auto name=g.g_markup_escape_text(f.value.c_str(),-1);
            string markup="<b>"+f.name+":</b> <a href=\""+url+"\">"+name+"</a>";
            g.g_free(url);g.g_free(name);
            g.gtk_label_set_markup(link,markup.c_str());
        }
        g.gtk_box_pack_start(body,link,0,0,3);
        return uri;
    }
    void completed(W body) {
        fileLink(body,page.fields.front());
        if(page.result->pdf.empty())return;
        const string uri=fileLink(body,page.fields.back());
        if(uri.empty())return;
        if(!pdf.load(uri.c_str())){
            if(!g.g_app_info_launch_default_for_uri(uri.c_str(),nullptr,nullptr))
                g.gtk_box_pack_start(body,label("Open the PDF from the results folder to view the report."),0,0,8);
            return;
        }
        auto area=g.gtk_drawing_area_new();
        g.gtk_widget_set_size_request(area,180,180);
        g.g_signal_connect_data(area,"draw",reinterpret_cast<Callback>(&PdfPreview::draw),&pdf,nullptr,0);
        g.gtk_box_pack_start(body,area,1,1,8);
        g.gtk_window_set_default_size(dialog,920,880);
    }
    void fields(W body) {
        auto grid=g.gtk_grid_new();
        g.gtk_grid_set_row_spacing(grid,6);
        g.gtk_grid_set_column_spacing(grid,16);
        g.gtk_container_set_border_width(grid,7);
        g.gtk_box_pack_start(body,page.progress?grid:scroll(grid),1,1,8);
        int row=0;
        for(size_t i=0;i<page.fields.size();++i){
            const auto& f=page.fields[i];
            auto title=section(i);
            if(!title.empty())g.gtk_grid_attach(grid,heading(title),0,row++,3,1);
            if(f.kind==Column){
                W cols=g.gtk_grid_new();
                g.gtk_grid_set_column_spacing(cols,8);
                g.gtk_grid_set_row_spacing(cols,4);
                g.gtk_grid_set_column_homogeneous(cols,1);
                g.gtk_grid_attach(grid,cols,0,row++,3,1);
                int col=0;
                while(i<page.fields.size()&&page.fields[i].kind==Column)field(cols,col++,i++);
                --i;
            }else{
                field(grid,row,i);
                row+=f.kind==Workflows?int(f.options.size()):1;
            }
        }
    }
    Action run(){
        dialog=g.gtk_dialog_new();
        g.gtk_window_set_title(dialog,"BridgePRS-2");
        g.gtk_window_set_position(dialog,1);
        bool data=page.fields.front().name=="Name";
        g.gtk_window_set_default_size(dialog,920,data?840:((page.commandPreview||page.progress)?660:455));
        auto content=g.gtk_dialog_get_content_area(dialog);
        auto banner=g.gtk_drawing_area_new();
        g.gtk_widget_set_size_request(banner,-1,bannerHeight);
        g.g_signal_connect_data(banner,"draw",reinterpret_cast<Callback>(&paintBanner),&g,nullptr,0);
        g.gtk_box_pack_start(content,banner,0,0,0);
        W body=g.gtk_box_new(1,0);
        g.gtk_container_set_border_width(body,18);
        g.gtk_box_pack_start(content,body,1,1,0);
        titleLabel=heading(page.title,true);
        g.gtk_box_pack_start(body,titleLabel,0,0,4);
        if(!page.error.empty())g.gtk_box_pack_start(body,label("Check inputs — "+page.error,true),0,0,5);
        if(!page.tip.empty())g.gtk_box_pack_start(body,label(page.tip,true),0,0,5);
        if(page.result)completed(body);else fields(body);
        footer(body);
        if(page.progress)timer=g.g_timeout_add(100,&updateProgress,this);
        g.gtk_widget_show_all(dialog);
        busy=false;
        int reply=g.gtk_dialog_run(dialog);
        busy=true;
        if(!failure.empty())throw std::runtime_error(failure);
        return finish(reply>0&&reply<=RemoveBase+1?Action(reply-1):Cancel);
    }
};
}
struct Window {
    Window(){
        // Keep GWAS numbers and model settings in the pipeline’s usual locale.
        gtk::api().gtk_disable_setlocale();
        if(!gtk::api().gtk_init_check(nullptr,nullptr))
            throw std::runtime_error("No graphical display available. Start the GUI from a Linux desktop terminal.");
    }
    Action show(Page& p) {return gtk::DialogForm(p).run();}
    ~Window() {
        auto& g=gtk::api();
        while(g.gtk_events_pending())g.gtk_main_iteration_do(0);
    }
};
}
