// Metal (anisotropic)
#version 400 compatibility

in V2F_OUT
{
  vec4 position;
  vec4 mv_position;
  vec4 mvp_position;
  vec4 view_normal;
  vec4 nrm_view_normal;
  vec4 color;
  vec4 vdata1, vdata2, vdata3, vdata4;
} v2f_out;

uniform vec3 intensity;
uniform float bump;
uniform sampler3D Noise;
uniform int shadow;
uniform sampler2D ShadowMap;

void main(void) 
{
  vec3 MCposition = v2f_out.vdata1.xyz;
  vec4 color = v2f_out.color;
  vec3 normal = v2f_out.nrm_view_normal.xyz;
  vec3 tangent = v2f_out.vdata2.xyz;
  vec3 light = v2f_out.vdata3.xyz;
  vec3 eye = -v2f_out.mv_position.xyz;
  vec4 vertex = v2f_out.position;

  vec3 ambient = 0.00001 * vec3(gl_LightSource[0].ambient);
  vec3 diffuse = 0.1 * vec3(gl_LightSource[0].diffuse); // 0.2
  vec3 specular = 0.7 * vec3(gl_LightSource[0].specular); // 0.6
  float exponent = 0.4 * gl_FrontMaterial.shininess; // 0.5

  vec3 n = length(normal) > 1.e-6 ? normalize(normal) : vec3(0., 0., 1.);
  vec3 t = normalize(tangent);

  // Tangent frame: t (along the strands), b (across the strands), n (normal)
  vec3 b = cross(n, t);
  float bl = length(b);
  if (bl > 1.e-6) b = b / bl;

  if (bump > 0. && bl > 1.e-6) // brushed metal: fine streaks along the tangent direction
  {
    // Position in the tangent frame. The noise is stretched along the
    // tangent (low frequency) and compressed across it (high frequency),
    // which produces fine streaks parallel to the brush direction.
    vec3 p = v2f_out.mv_position.xyz;
    float u = dot(p, t); // along the strands
    float v = dot(p, b); // across the strands
    // Two noise samples at different scales/offsets: the first gives the
    // main streaks, the second breaks their regularity.
    vec4 nv1 = texture3D(Noise, vec3(u * 1.0, v * 10.0, 0.0));
    vec4 nv2 = texture3D(Noise, vec3(u * 1.0 + 0.5, v * 10.0 + 0.5, 0.5));
    float streak = nv1.r * 1.5 + nv2.g * 1.5 + nv1.a * 4.0; // ~[0,1.4]
    streak = clamp(streak, 0.0, 1.0);

    // Perturb the tangent within the tangent plane (along the bitangent).
    // This rotates the brush direction and makes the anisotropic highlight
    // wobble, producing the brushed streaks. The strength is scaled by bump
    // (shaderParam2) so the streaks become clearly visible.
    float strength = 0.02 * bump; // bump = 40 -> 0.8
    t = normalize(t + (streak - 0.5) * strength * b);

    // Perturb the normal along the bitangent so the streaks also appear as
    // surface relief (bumps) in the normal-based shading below.
    float bumpAmp = 0.02 * bump;
    n = normalize(n + (streak - 0.5) * bumpAmp * b);
  }

  vec3 l = normalize(light);
  vec3 e = normalize(eye);
  float dl = dot(t, l);
  float de = dot(t, e);
  float dr = sqrt(max(0.0, 1.0 - dl*dl));

  //vec3 colorl = vec3(color.r, color.g, color.b)*0.25;
  //vec3 col = ambient + intensity * diffuse * max(0.0, dr) + specular * intensity * pow(max(dr*sqrt(1.0 - de*de)-dl*de,0.), exponent);
  //colorl += col;
  //colorl = clamp(colorl, 0., 1.);

  vec3 colorl = vec3(color.r, color.g, color.b);
  vec3 col = colorl*0.25 + ambient + diffuse * colorl * max(0.0, dr) + specular * intensity * pow(max(dr*sqrt(1.0 - de*de)-dl*de,0.), exponent);

  // Bump relief: normal-based diffuse so the bumps are visible even outside
  // the anisotropic highlight band.
  if (bump > 0.)
  {
    float diffN = max(dot(n, l), 0.0);
    col += diffuse * colorl * diffN;
  }
  colorl = clamp(col, 0., 1.);

  vec4 color2 = vec4(colorl, color.a);

  float shadowValue = 1.;
  if (shadow > 0)
  {
    vec3 L = normalize(gl_LightSource[0].position.xyz+eye);
    
    // Coords -> texCoords
    vec4 ShadowCoord = gl_TextureMatrix[0] * vertex;
    vec4 shadowCoordinateW = ShadowCoord / ShadowCoord.w;

    // Used to lower moire pattern and self-shadowing
    //shadowCoordinateW.z -= 0.00001;
    float dotNL = dot(n, L);
    shadowCoordinateW.z -= (abs(dotNL)+0.1)*0.00001;

    // Z buffer du point dans la texture rendu du pt de vue de la lumiere
    float distanceFromLight = texture2D(ShadowMap, shadowCoordinateW.st).r;
    float s = shadowCoordinateW.s;
    float t = shadowCoordinateW.t;      
    if (ShadowCoord.w > 0.0 && s > 0.001 && s < 0.999 && t > 0.001 && t < 0.999)
    {
      //shadowValue = distanceFromLight < shadowCoordinateW.z ? 0.5 : 1.0;
      if (distanceFromLight < shadowCoordinateW.z - 0.001) shadowValue = 0.5;
      else if (distanceFromLight >= shadowCoordinateW.z) shadowValue = 1.;
      else shadowValue = 500.*distanceFromLight-499.*shadowCoordinateW.z;
    }  
  }

  gl_FragColor = shadowValue * color2;
  gl_FragColor.a = color.a;
}
