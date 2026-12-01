#version 120

varying vec4 P0; // Coordonnée du point dans l'espace image
varying vec4 vP; // Coordonnée du point dans l'espace caméra
varying vec4 e1; // Direction du premier triangle
varying vec4 e2; // Direction du second triangle orthogonal au premier
varying vec4 e3; // Direction suivant le vecteur "vitesse"
varying vec4 position; // Position du point dans l'espace réel
varying vec4 normal; // Normal à la surface
varying vec4 color; // Une des trois couleurs à donner au vecteur vitesse
varying vec4 translation; // Petite translation pour que le vecteur ne soit pas
                          // confondu avec le triangle portant le champ
uniform float scale; // Taille du vecteur
uniform int fix_length; // Normalisation (= 1) du champs ou non ( =0 )

void main()
{
    gl_Position = ftransform();
    position = gl_Vertex;
    P0 = gl_Position;
    vP    = gl_ModelViewMatrix * gl_Vertex;
    color    = gl_Color;
    translation = gl_ModelViewProjectionMatrix*(5.E-3*scale*vec4(gl_Normal,0.));
    if ( translation.z > 0. ) 
        translation = vec4(translation.xy, -translation.z, translation.w);
    vec4 transpos = vec4(gl_Color.xyz,0.) - vec4(0.5,0.5,0.5,0.0);
    transpos = (1-fix_length)*transpos + fix_length*normalize(transpos);
    float s = 0.2*scale;
    bool bx = (transpos.x > 1.E-6)||(transpos.x < -1.E-6);
    bool by = (transpos.y > 1.E-6)||(transpos.y < -1.E-6);
    bool bz = (transpos.z > 1.E-6)||(transpos.z < -1.E-6);

    e1 = by ? gl_ModelViewProjectionMatrix*(s*vec4(transpos.y,-transpos.x,0.,0.)) :
	             gl_ModelViewProjectionMatrix*(s*vec4(transpos.z,0.,-transpos.x,0.));
    e2 = bx ? gl_ModelViewProjectionMatrix*(s*vec4(transpos.z,0.,-transpos.x,0.)) :
	             gl_ModelViewProjectionMatrix*(s*vec4(0.,transpos.z,-transpos.y,0.));
    normal = vec4(gl_NormalMatrix * gl_Normal,0.);
    e3 = gl_ModelViewProjectionMatrix*(scale*vec4(transpos.xyz,0.));
}
