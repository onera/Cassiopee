#version 120

varying vec4 P0; 
varying vec4 translation; 
varying vec4 position; 
varying vec4 normal; 
varying vec4 color; 
uniform float scale;
uniform int fix_length;

void main()
{
    gl_Position = ftransform();
    position = gl_Vertex;
    P0 = gl_Position;
    vec4 transpos = vec4(gl_Color.xyz,0) - vec4(0.5,0.5,0.5,0.0);
    transpos = (1-fix_length)*transpos + fix_length*normalize(transpos);
    translation = gl_ModelViewProjectionMatrix*(scale*vec4(transpos.xyz,0.));
    //translation = (1-fix_length)*translation + fix_length*normalize(translation);
    normal   = vec4(gl_Normal,0.);
    color    = gl_Color;
}
