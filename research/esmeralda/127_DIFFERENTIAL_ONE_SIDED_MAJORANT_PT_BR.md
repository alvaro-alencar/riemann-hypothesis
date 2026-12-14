# Etapa 127 — Regularizador diferencial: majorante na direção antes bloqueada

14/12/2026. HEAD inicial dc752d32b03818591f14df40f96f2260bd624594 (126), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 124–126, 38, 88 e 90. Ganho: abandonamos a exigência de positividade do kernel físico sem abandonar a positividade do multiplicador espectral. Construímos uma minorante da dobradiça, obtendo a direção FAVORÁVEL no setor central de seis fatores, que a etapa 126 não conseguia com kernels positivos. A banda continua [-T,T]. Não afirmamos controle da soma espectral principal.

## 1. Construção e prova exata

Notação da 126: L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H; t sf com r=2m, a_i=log p_i/L, x_S=sum_i a_i-2sum_{i in S}a_i. A/L=sum_S (-1)^|S| (x_S)_+. K=K_k, k>=2 fixo, densidade par não negativa de banda 1; phi=phi_k sua transformada; B(s)=integral_s^infinito (y-s)K(y)dy, s>=0. Escreva h^+_T=h*K_T, h=x_+, de modo que

    h^+_T(x)-h(x)=B(T|x|)/T.

Defina h^-_T=h^+_T+T d(h^+_T)/dT. Diferenciando a identidade exata, não uma aproximação,

    h^-_T(x)-h(x)=|x|B'(T|x|)
                =-|x| integral_(T|x|)^infinito K(y)dy <=0.       (1)

Em particular h^-_T(0)=h(0)=0. Temos h^-<=h<=h^+ EM TODA A RETA. A construção equivale à convolução pelo kernel assinado K_T+T dK_T/dT, isto é, T[2K(y)+yK'(y)] com y=Tx. A massa é 1 e o primeiro momento absoluto é finito, pois K=O((1+|y|)^-2k) e K'=O((1+|y|)^-2k); integração por partes dá a massa e a paridade. Não é densidade positiva (senão a convexidade de h impediria (1) estrita). Diferenciação da convolução legítima por essa mesma dominância local em T>0.

Ponha A^-=L sum_S (-1)^|S| h^-_T(x_S); A^+=A_{k,T} da 126. O multiplicador da nova integral de senos é

    psi(s)=phi(s)-s phi'(s),
    A^-/L=-(-1)^m 2^(2m)/pi
          integral_0^T psi(u/T) prod_i sin(u a_i) du/u².         (2)

A densidade f_k da soma de 2k caixas uniformes é par, não crescente para s>=0: convoluir uma função par não crescente com uma caixa centrada preserva a propriedade, pois a derivada da integral móvel é f(s+b)-f(s-b)<=0. Indução começando por uma caixa, e continuidade depois da convolução, provam a afirmação. Logo phi=f_k/f_k(0)>=0, phi'<=0 para s>0; psi>=0 e é limitada, suportada em [-1,1]. Não é necessário psi<=1. A diferenciação espectral também é legítima: phi é C^1 com phi(1)=phi'(1)=0 e produto/u²=O(u^(2m-2)) perto de zero. Para k=2 explicitamente,

    psi(s)=1+6s²-12s³,             0<=s<=1/2;
           2(1-s)²(1+2s),          1/2<=s<=1;
           0,                       s>=1.

Seu máximo é 11/9, atingido em s=1/3 (derivação direta). Assim o ganho unilateral não exige multiplicador espectral de sinal variável. O sinal EXTERNO de (2) continua indispensável; psi>=0 não torna o produto de senos positivo.

## 2. Cota pontual na direção útil

Fixe m>=2 e 1/(m+1)<c<1/m. C(n) contém os t sf da janela com exatamente 2m fatores >n^c. Como na 126, para |S|!=m vale |x_S|>=gamma=(m+1)c-1>0 para n suficientemente grande. Para s>=0, |B'(s)|<<_k (1+s)^-(2k-1). Consequentemente ambos os erros da dobradiça têm envelope <<_k T^-1 (1+T|x|)^-(2k-2), e o erro de h^- ainda se anula exatamente em x=0. Nos subconjuntos centrais |S|=m os sinais de Liouville são todos s_m=(-1)^m; o erro de h^- é não positivo e o de h^+ não negativo. Nos demais, cada erro é O_{m,c,k}(T^-(2k-1)). Portanto

    [s_m(A^- - A)]_+ <<_{m,c,k} L/T^(2k-1),
    [-s_m(A^+ - A)]_+ <<_{m,c,k} L/T^(2k-1).                 (3)

O segundo é a 126; o primeiro é a nova direção. Escolha A^up=A^- se m ímpar e A^+ se m par, e A^low na ordem inversa. Usando a contagem de rugosos O_c(H/L) da 124, W<=15/8, para qualquer subconjunto D de C(n) (incluindo qualquer máscara Q, mesmo adaptativa),

    (1/H) sum_{t in D} W(t)[A(t)-A^up(t)]_+
                  <<_{m,c,k} T^-(2k-1),
    (1/H) sum_{t in D} W(t)[A^low(t)-A(t)]_+
                  <<_{m,c,k} T^-(2k-1).                      (4)

Em particular, no setor de seis fatores com 1/4<c<1/3, temos agora uma MAJORANTE de banda finita com perda O(H/T^(2k-1)), e k pode ser arbitrário fixo. A 126 só fornecia essa ordem para uma MINORANTE usando o kernel positivo. Não se trata de uma melhora da cota absoluta: a prova da 124 por incidência ainda dá O(H(T^-2+n^-.18/T)) para ambos os regularizadores. (4) não se estende à totalidade do setor seis para c<=1/4, pois cardinalidades de paridade oposta podem aproximar o centro. Tampouco afirma que a majorante espectral seja pequena.

## 3. Cancelamento de área e alvo aritmético explícito

A média das duas aproximações h^0=(h^++h^-)/2 tem erro F(T|x|)/T, onde F(s)=[B(s)+sB'(s)]/2. Integração por partes (sB(s)->0) dá

    integral_0^infinito F(s)ds=0.                            (5)

As áreas absolutas unilaterais são iguais: integral B(s)ds=integral -sB'(s)ds=(1/2)integral_0^infinito y²K(y)dy>0. Logo a troca de sinal NÃO elimina o erro absoluto quadrático. A média tem multiplicador phi_0=phi-(s/2)phi', também não negativo. A expansão em zero cancela o termo quadrático: phi_0=1+O(s³) para k=2 e 1+O_k(s^4) para k>=3 (f_k é C^(2k-2) e par). Para k=2, phi_0(s)=1-3s³ na primeira metade da banda.

A (5) sugere uma entrada aritmética distinta de majorar incidências. Formule-a com precisão: para qualquer classe fixa de rugosos sf de paridade par da 124, defina a medida assinada

    mu_n=(L/H) sum_t W(t) sum_{S} (-1)^|S| delta_{|x_S|}.

A variação total é O_c(1) pela contagem de rugosos, e o erro normalizado de A^0=(A^++A^-)/2 é exatamente (1/T) integral F(Tv)dmu_n(v). Se, HIPOTETICAMENTE, existirem s0>0, b_n=O(1), M=O(1) e epsilon_n>=0 tais que, uniformemente 0<=v<=s0,

    |mu_n([0,v])-b_n v| <= epsilon_n+M v²,                    (6)

então para k>=3 o erro normalizado assinado é

    O_{c,k,s0}(epsilon_n/T + T^-3).                          (7)

Prova: subtraia b_n dv em [0,s0]. A função acumulada restante satisfaz (6), incluindo eventual átomo em zero. Integração por partes de Stieltjes com g(v)=F(Tv)/T produz o termo de borda em s0 e a integral de -F'(Tv) vezes a acumulada, com erro << epsilon_n/T + M/T³, pois |F'(s)|<<_k (1+s)^-(2k-1), e integral s²|F'| finita. O termo de borda e a parte v>s0 custam O(T^-(2k-1)) pela variação limitada e envelope; a extensão da integral b_n dv ao infinito é legítima com erro da mesma ordem, e (5) a anula. Nenhuma hipótese de RH usada na identidade ou na implicação; (6) NÃO foi demonstrada, nem decorre da cota superior de incidências da 124. Não se pode promover (7) a cota incondicional. A hipótese exige informação assinada e de primeira ordem nas incidências, não apenas contagem absoluta. Não se afirma uniformidade em máscaras adaptativas para (6).

## 4. Fonte e testes

Fonte primária de contexto consultada: E. Carneiro e F. Littmann, Entire approximations for a class of truncated and odd functions, https://arxiv.org/abs/1309.1527 , introdução e Teorema 2 (majorantes/minorantes de banda finita). Também https://arxiv.org/abs/1106.0567 , introdução. Os artigos não são invocados como prova da construção diferencial; (1)–(7) foram deduzidas aqui a partir da 124/126. Não reivindicamos prioridade científica nem optimalidade. A contagem de rugosos da 124 é uma entrada interna ainda sem auditoria independente.

Código differential_one_sided_test.js: primeira tentativa falhou por precedência sintática de menos unário e exponenciação; corrigida, duas execuções V8 deram a mesma saída abaixo. A segunda ocorreu antes da publicação do corpo run. As comparações usam integral de K em [0,T|x|], com B(0) cancelado pela soma alternada, versus quadratura Simpson independente em frequência. Os vetores sintéticos são equilibrados, e os físicos usam primos distintos por divisão de teste, produtos, posição da janela e corte de rugosidade checados por BigInt. Separação logarítmica, derivadas e quadraturas são de ponto flutuante, não certificadas. Nenhuma amostra demonstra (6) ou a distribuição assintótica.

Saída efetiva:
```json
{
  "multiplierChecks": 903,
  "geometryChecks": 1920,
  "physicalVectors": 12,
  "comparisons": 288,
  "centralChecks": 4608,
  "maxError": 1.6244996459136019e-9,
  "maxPsi2": 1.2222222222222223,
  "flattening": [
    [
      2,
      0.1,
      0.05399999999999994,
      0.0029999999999998916
    ],
    [
      2,
      0.05,
      0.014249999999999985,
      0.0003750000000000142
    ],
    [
      2,
      0.025,
      0.0036562500000000275,
      0.000046875000000001776
    ],
    [
      3,
      0.1,
      0.07850454545454377,
      0.003129545454543692
    ],
    [
      3,
      0.05,
      0.020235937499999856,
      0.00021285511363633436
    ],
    [
      3,
      0.025,
      0.0050996138139186575,
      0.000013842773435746025
    ],
    [
      4,
      0.1,
      0.10553811920529832,
      0.005518410596026868
    ],
    [
      4,
      0.05,
      0.02744723178807984,
      0.00036390728476853873
    ],
    [
      4,
      0.025,
      0.0069305200745033435,
      0.000023066535596028004
    ]
  ]
}
```

Decisão: substituir o kernel positivo único pela família diferencial, mantendo a banda e o produto multiplicativo. A obstrução da 126 era específica à direção do kernel positivo, não uma impossibilidade de majorar por banda finita. A nova tarefa é controlar a soma espectral da majorante em seis fatores e, para regiões mistas, testar a regularidade assinada (6), não simplesmente elevar k. Não obtivemos E_Q/H<2, melhoria em R_Q, controle dos quadrados próprios nesta rodada, revisão independente ou certificação Lean. Legendre e RH permanecem em aberto. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
