#version 120

varying vec4 P0; // Coordonnées dans l'espace réel
varying vec4 vP; // Coordonnées dans l'espace caméra
varying vec4 e1; 
varying vec4 e3; 
varying vec4 position; 
varying vec4 normal; 
varying vec4 color; 
varying vec4 translation; 
uniform float scale;
uniform int fix_length;

void main()
{
    gl_Position = ftransform();
    position = gl_Vertex;
    P0 = gl_Position;
    vP = gl_ModelViewMatrix * gl_Vertex;
    color = gl_Color;
    translation = gl_ModelViewProjectionMatrix*(5.E-2*scale*vec4(gl_Normal,0.));
    if ( translation.z > 0. ) 
	    translation = vec4(translation.xy, -translation.z, translation.w);
    vec4 transpos = vec4(gl_Color.xyz,0.) - vec4(0.5,0.5,0.5,0.0);
    transpos = (1-fix_length)*transpos + fix_length*normalize(transpos);
    float s = 0.5*scale;
    bool bx = (transpos.x > 1.E-6)||(transpos.x < -1.E-6);
    bool by = (transpos.y > 1.E-6)||(transpos.y < -1.E-6);
    bool bz = (transpos.z > 1.E-6)||(transpos.z < -1.E-6);
    e1 = s*vec4((abs(transpos.x)+abs(transpos.y)+abs(transpos.z)),0.,0.,0.);
    /*e1 = by ? gl_ModelViewProjectionMatrix*(s*vec4(transpos.y,-transpos.x,0.,0.)) :
	             gl_ModelViewProjectionMatrix*(s*vec4(transpos.z,0.,-transpos.x,0.));*/
    normal = vec4(gl_NormalMatrix * gl_Normal,0.);
    e3 = gl_ModelViewProjectionMatrix*(scale*vec4(transpos.xyz,0.));
}
