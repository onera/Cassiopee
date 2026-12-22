// Texture billboarding
#version 150 compatibility

uniform sampler2D BTex;
uniform int Ni;
uniform int Nj;

varying vec4 initColor;

void main()
{
  vec2 index = gl_TexCoord[0].st;

  // Decode texture index (r) and color factor (cr) from initColor.r
  int part = int(initColor.r * 65280.);
  int e2 = part / 255;
  int e1 = part - 255 * e2;
  float r = float(e1) / 255.;
  float cr = float(e2) / 255.;

  // Select the sub-texture in the atlas
  float NiF = float(Ni);
  float NjF = float(Nj);
  float di = 1. / NiF;
  float dj = 1. / NjF;
  int p = int(r * NiF * NjF);
  int pj = p / Ni;
  int pi = p - pj * Ni;
  index.x = (index.x + float(pi)) * di;
  index.y = (index.y + float(pj)) * dj;

  vec4 tex = texture2D(BTex, index);
  vec3 c2 = vec3(cr, initColor.g, initColor.b);
  vec3 c1 = tex.rgb * c2;

  gl_FragColor = vec4(c1, clamp(tex.a + initColor.a - 1., 0., 1.));
}
