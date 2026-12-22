//
// Marble shader
//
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

uniform sampler3D Noise;
uniform vec3 MarbleColor;
uniform vec3 VeinColor;
uniform int shadow;
uniform sampler2D ShadowMap;

// light is on?
uniform int lightOn;

void main()
{
  vec3 MCposition = v2f_out.vdata1.xyz;
  vec3 Nv = v2f_out.view_normal.xyz;
  vec3 P  = v2f_out.mv_position.xyz;
  vec4 initColor = v2f_out.color;
  vec4 vertex = v2f_out.position;

  // Marble veins from noise
  vec4 noisevec = texture3D(Noise, MCposition);
  vec4 d = abs(noisevec - vec4(0.25, 0.125, 0.0625, 0.03125));
  float intensity = d.x + d.y + d.z + d.w;
  float sineval = sin(MCposition.y * 6.0 + intensity * 12.0) * 0.5 + 0.5;
  vec3 color = mix(VeinColor, MarbleColor, sineval);

  vec3 N = normalize(Nv);
  vec3 L = normalize(gl_LightSource[0].position.xyz - P);
  vec4 col;
  float dotNL = 0.;

  // Phong
  if (lightOn == 1)
  {
    vec3 E = normalize(-P);
    dotNL = dot(N, L);
    if (dotNL < 0.) { N = -N; dotNL = -dotNL; }
    vec3 R = normalize(-reflect(L, N));
    vec4 Iamb = gl_LightSource[0].ambient;
    vec4 Idiff = gl_LightSource[0].diffuse * max(dotNL, 0.0);
    vec4 Ispec = gl_LightSource[0].specular * pow(max(dot(R, E), 0.0), 0.2*gl_FrontMaterial.shininess);

    col = vec4(color, initColor.a);
    col = clamp(Iamb + col*Idiff + Ispec, 0., 1.);
  }
  else
  {
    col = vec4(color, initColor.a);
  }

  float shadowValue = 1.;
  if (shadow > 0)
  {
    // Coords -> texCoords
    vec4 ShadowCoord = gl_TextureMatrix[0] * vertex;
    vec4 shadowCoordinateW = ShadowCoord / ShadowCoord.w;

    // Used to lower moire pattern and self-shadowing
    float dotNLs = (lightOn == 1) ? dotNL : dot(N, L);
    shadowCoordinateW.z -= (abs(dotNLs) + 0.1)*0.00001;

    float s = shadowCoordinateW.s;
    float t = shadowCoordinateW.t;
    if (ShadowCoord.w > 0.0 && s > 0.001 && s < 0.999 && t > 0.001 && t < 0.999)
    {
      // Z buffer du point dans la texture rendu du pt de vue de la lumiere
      float distanceFromLight = texture2D(ShadowMap, shadowCoordinateW.st).r;
      if (distanceFromLight < shadowCoordinateW.z - 0.001) shadowValue = 0.5;
      else if (distanceFromLight >= shadowCoordinateW.z) shadowValue = 1.;
      else shadowValue = 500.*distanceFromLight - 499.*shadowCoordinateW.z;
    }
  }

  gl_FragColor = shadowValue * col;
  gl_FragColor.a = initColor.a;
}
