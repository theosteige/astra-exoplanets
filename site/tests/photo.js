{
 const before=[screenCanvas.width,screenCanvas.height]
 const sizes=[photoDimensions(1536,864,false),photoDimensions(390,844,true)]
 console.log('PHOTO SIZES',JSON.stringify(sizes))
 // Exercise the full render/readback path without triggering a download.
 const photo=await photograph(1024,576)
 const header=await photo.slice(0,520).arrayBuffer()
 const dv=new DataView(header),text=new TextDecoder().decode(header)
 if(dv.getUint32(16)!==1024||dv.getUint32(20)!==576||!text.includes('planet candidate')||
    !text.includes('CC BY 4.0')||screenCanvas.width!==before[0]||screenCanvas.height!==before[1])throw Error('Photo dimensions or credit failed')
 const read=await createImageBitmap(photo)
 if(read.width!==1024||read.height!==576||photo.size<150000)throw Error('Photo decode failed')
 read.close()
 console.log('PHOTO PASSED',photo.size,'bytes','gl',gfx.gl.getError())
 draw(clock())
}
