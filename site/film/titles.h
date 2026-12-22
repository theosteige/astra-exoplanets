// All titles are optional. The WebGL experience draws its UI in a separate DOM layer.
// The film composits these compact Core Text elements into the bottom-up RGBA output.
#import <CoreText/CoreText.h>
#import <CoreGraphics/CoreGraphics.h>

static double smooth(double x){x=clamp(x,0.,1.);return x*x*(3.-2.*x);}
static double dissolve(double t,double start,double end,double duration=.92){
 return smooth((t-start)/duration)*smooth((end-t)/duration);
}
struct Layer{
 vector<unsigned char> bits;
 CGContextRef ctx;
 int w,h;
 double scale,logicalHeight;
 Layer(double s,double logicalWidth,double logicalH):scale(s),logicalHeight(logicalH){
  w=ceil(s*logicalWidth);h=ceil(s*logicalH);bits.resize(w*h*4);
  CGColorSpaceRef rgb=CGColorSpaceCreateDeviceRGB();
  ctx=CGBitmapContextCreate(bits.data(),w,h,8,4*w,rgb,kCGImageAlphaPremultipliedLast|kCGBitmapByteOrder32Big);
  CGColorSpaceRelease(rgb);
  CGContextScaleCTM(ctx,s,s);
  CGContextSetAllowsFontSmoothing(ctx,false);
 }
 ~Layer(){CGContextRelease(ctx);}
 void shadow(double blur){
  CGColorRef color=CGColorCreateGenericRGB(0.,.01,.04,.79);
  CGContextSetShadowWithColor(ctx,CGSizeMake(0.,-1.5),blur,color);
  CGColorRelease(color);
 }
 void text(NSString* msg,double x,double y,double size,double tracking,double align=0.,bool medium=false,double r=.96,double g=.98,double b=1.){
  CTFontRef face=CTFontCreateWithName(medium?CFSTR("AvenirNext-DemiBold"):CFSTR("AvenirNext-Medium"),size,nullptr);
  CGColorRef color=CGColorCreateGenericRGB(r,g,b,1.);
  NSDictionary* d=@{(__bridge NSString*)kCTFontAttributeName:(__bridge id)face,
   (__bridge NSString*)kCTForegroundColorAttributeName:(__bridge id)color,
   (__bridge NSString*)kCTKernAttributeName:@(tracking)};
  NSAttributedString *line=[[NSAttributedString alloc] initWithString:msg attributes:d];
  CTLineRef l=CTLineCreateWithAttributedString((__bridge CFAttributedStringRef)line);
  double len=CTLineGetTypographicBounds(l,nullptr,nullptr,nullptr);
  CGContextSetTextPosition(ctx,x-align*len,logicalHeight-y);
  CTLineDraw(l,ctx);
  CFRelease(l);CGColorRelease(color);CFRelease(face);
 }
 void apply(unsigned char *frame,double x,double y,double amt){
  if(amt<=.001)return;
  CGContextFlush(ctx);
  int left=round(x*scale),top=round(y*scale),a=round(amt*255);
  for(int j=0;j<h;j++){
   if(top+j<0||top+j>=height)continue;
   auto src=&bits[j*w*4];
   for(int i=0;i<w;i++,src+=4){
    if(src[3]==0||i+left<0||i+left>=width)continue;
    auto dst=frame+((height-1-top-j)*width+left+i)*4;
    int q=255-(src[3]*a+127)/255;
    for(int k=0;k<3;k++)dst[k]=min(255,(src[k]*a+dst[k]*q+127)/255);
   }
  }
 }
};
static void paintTitles(NSDictionary* frame,unsigned char *rgba){
 const double t=[frame[@"seconds"] doubleValue],s=height/1080.,wide=width/s;
 auto location=[&](double lo,double hi,NSString* title,NSString* sub){
  double alpha=dissolve(t,lo,hi,1.05);if(alpha<.002)return;
  Layer layer(s,544,113);layer.shadow(8.);
  layer.text(title,21,44,21,4.35,0.,true);
  if(sub.length)layer.text(sub,21,73,17,.52,0.,false,.845,.913,.976);
  layer.apply(rgba,wide*.047-21,45.+6.*(1.-alpha),alpha);
 };
 location(.83,6.56,@"EARTH",nil);
 location(11.46,16.74,@"THE MOON",nil);
 location(21.26,26.78,@"SATURN",nil);
 location(28.12,32.72,@"THE SOLAR SYSTEM",nil);
 location(40.35,48.38,@"TOI-2215",@"231 light-years from Earth");
 location(55.53,64.7,@"PLANET CANDIDATE",@"Artist’s impression");
 location(81.14,92.5,@"14.245 DAYS",@"One orbit · Sizes enlarged");
 location(96.2,107.7,@"3 H 28 MIN",@"Time across the star");
 location(115.68,119.91,@"TOI-2215",@"Planet candidate · Artist’s impression");
 const double compare=dissolve(t,109.35,114.28,.8);
 if(compare>.001){
  const double r=.309,earth=r/2.62,cx=.5*wide;
  Layer label(s,330,66);label.shadow(7.);
  label.text(@"Earth",165,39,20,1.3,.5,false);
  label.apply(rgba,cx-1080.*(r+.057)-165,1080.*(.469+r),compare);
  Layer planet(s,330,66);planet.shadow(7.);
  planet.text(@"2.62 × Earth",165,39,20,1.3,.5,false);
  planet.apply(rgba,cx+1080.*(earth+.057)-165,1080.*(.469+r),compare);
 }
 const double graph=dissolve(t,95.75,107.8,.67);
 if(graph>.001){
  static NSDictionary *observations=[NSJSONSerialization JSONObjectWithData:[NSData dataWithContentsOfFile:@"web/transit.json"] options:0 error:nil];
  NSArray *model=observations[@"model"], *samples=observations[@"samples"];
  double hour=[frame[@"state"][4] doubleValue];
  double first=[model[0][0] doubleValue],last=[model.lastObject[0] doubleValue];
  int n=int(model.count)-1;
  double v=clamp((hour-first)*n/(last-first),0.,double(n));int j=min(n-1,int(floor(v)));
  double ppm=(1.-v+j)*[model[j][1] doubleValue]+(v-j)*[model[j+1][1] doubleValue];
  Layer trace(s,844,181);
  CGContextRef g=trace.ctx;
  auto px=[](double hour){return 422.+798.*hour/4.7;};
  auto py=[](double flux){return 111.+flux/23.5;};
  CGContextSetLineWidth(g,1.2);
  CGContextSetRGBStrokeColor(g,.73,.85,1.,.4);
  CGContextMoveToPoint(g,23,111);CGContextAddLineToPoint(g,821,111);CGContextStrokePath(g);
  trace.shadow(5.);
  CGContextSetRGBFillColor(g,.55,.859,1.,1.);
  for(NSArray *sample in samples){
   double h=[sample[0] doubleValue];if(fabs(h)>2.35)continue;
   CGContextFillEllipseInRect(g,CGRectMake(px(h)-3.75,py([sample[1] doubleValue])-3.75,7.5,7.5));
  }
  CGContextSetLineWidth(g,2.1);
  CGContextSetRGBStrokeColor(g,1.,.849,.59,1.);
  CGContextMoveToPoint(g,23,111);
  for(NSArray *p in model){
   double h=[p[0] doubleValue];if(fabs(h)>2.35)continue;
   CGContextAddLineToPoint(g,px(h),py([p[1] doubleValue]));
  }
  CGContextStrokePath(g);
  CGContextSetLineWidth(g,1.45);
  CGContextSetRGBStrokeColor(g,.96,.98,1.,.7);
  CGContextMoveToPoint(g,px(hour),17);CGContextAddLineToPoint(g,px(hour),134);CGContextStrokePath(g);
  CGContextSetRGBFillColor(g,1.,.97,.911,1.);
  CGContextFillEllipseInRect(g,CGRectMake(px(hour)-6.,py(ppm)-6.,12.,12.));
  trace.text(@"TESS data",23,29,17,.55,0.,false,.55,.86,1.);
  NSString *loss=[NSString stringWithFormat:@"Starlight  %@%.3f%%",ppm<-.5?@"−":@"",abs(ppm)/10000.];
  trace.text(loss,821,29,17,.55,1.,false,1.,.869,.653);
  trace.apply(rgba,wide*.5-422.,834.,graph);
 }
}
